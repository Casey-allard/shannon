# w09 — Mathematical red-team of POVM verifier acceptance for `m=11` on `C7 ⊠ C7`

**Agent:** `lq-pod6/lq-p6-w09` (Pod 6 verifier)
**Tree:** `tree-cf3b9aaf4be9b9c1` (lower-bound and α*(C7²) 144-agent campaign)
**Date:** 2026-12-20
**Scope:** read-only audit of the exact CLMW / Cubitt–Leung–Matthews–Winter
entanglement-assisted zero-error formulation and of what a verifier can and
cannot accept for an `m=11` code on `C7 ⊠ C7`.  No claim of an `m=11` witness
and no corridor movement is made.  All files written by this task are under
`runs/round1/pod6_verifier/agents/lq-p6-w09/`.

**Artifacts.**
- `AUDIT_NOTE.md` (this note)
- `redteam_povm_acceptance.py` — exact/Q(i) + float64 acceptance evaluator,
  positive controls, weak-predicate counterexamples, graph invariants.
- `results.json` — captured machine-readable outcomes of the script.
- `run_log.txt` — captured stdout/stderr and exit status of the mandated run.
- `ACCEPTANCE_CRITERIA.json` — compact proposed verifier contract/tolerances.
- `submission.json` — campaign evidence-contract record.

**Bottom line.**
1. A valid `m`-message code is exactly a **message-indexed** family of PSD
   Bob residual operators `β_i^u` (`i∈[m]`, `u∈V(G)`), with one common PSD
   `H`, `Tr H=1`, equal completeness `Σ_u β_i^u = H` **as operators for every
   message**, PSD effects, and `β_i^u β_j^v=0` for all distinct `i≠j` and all
   **confusable** pairs `u≍v` (closed-neighbourhood, including `u=v`).
2. For `G=C7⊠C7`: 49 vertices, degree 8, closed neighbourhood 9, 196 edges,
   441 ordered closed confusable pairs, `α=10`.  Using Cartesian adjacency
   (`degree 4`, closed neighbourhood 5), the direct/tensor graph, the open
   neighbourhood (excluding `u=v`), the complement/non-confusable mask, or
   only one message's pairs is unsound and each is exhibited as a non-code
   that passes the weak predicate.
3. Rank-one vectors/frames are equivalent **provided multiple vectors per
   `(message,vertex)` are allowed** (`β_i^u = Σ_a w_{i,u,a} w_{i,u,a}^*`).  The
   single-vector-per-vertex frame `W_i∈C^{49×r}` used by the prior search is
   only a sufficient ansatz, not a WLOG normal form; general PSD effects must
   be accepted.  Rank-deficient `H` is legitimate (e.g. all classical codes
   have `rank H=1`); it must be handled on its support, not rejected, and
   projecting to `supp(H)` before checking PSD can hide an indefinite block
   (CE11).
4. Exactly verifiable over `Q(i)` (rational real+imaginary matrices): Hermiticity,
   trace, operator equality, zero products, and PSD (exact 2r×2r realification
   plus symmetric LDL).  Rational rank-one vector frames with rational vectors
   are likewise exact.  General floating-point data are only numerical
   *candidates*: a residual gate `<1e-12` (any positive tolerance) necessarily
   admits non-codes (CE6/CE10), so the verifier must label numerical passes as
   numerical candidates and must not call them exact codes/theorems.
5. Proposed exact/numerical acceptance contract and tolerances are in §6 and
   `ACCEPTANCE_CRITERIA.json`; all intentional counterexamples pass their weak
   predicate and fail strict numeric + exact checks in `results.json`
   (`all_assertions_pass: true`).

---

## 1. Exact formulation: POVM effects, shared state, and rank-one frames

### 1.1 Definition (CLMW / α*)

Let `G=(V,E)` be a finite simple graph.  `α*(G)` is the largest `m` for which
there exist a finite-dimensional space and a one-shot entanglement-assisted
zero-error protocol with `m` messages.  Equivalently (the ensemble form used
in the prior campaign and in `2026-12-20_alpha-star-c7-sq/notes/operator_lemmas.md`):

> There exist `r≥1`, a Hermitian PSD `H∈M_r(C)` with `Tr H=1`, and Hermitian
> PSD `β_i^u∈M_r(C)` for every message `i∈[m]` and vertex `u∈V(G)` such that
> **(Z1)** `Σ_{u∈V} β_i^u = H` for every `i∈[m]` (same operator, not only
> same trace);
> **(Z2)** `β_i^u β_j^v = 0` for all `i≠j` and all `(u,v)` with `u=v` or
> `{u,v}∈E(G)` (closed-neighbourhood confusability).

Here `u` is the vertex/message-outcome symbol Bob associates to the decoding,
and `i` is Alice's message.  These are the **Bob-side unnormalised residual
operators**, not a single vertex-indexed POVM.

### 1.2 Operational ⟷ ensemble equivalence

Given a shared state `ρ_AB` and, for each message `i`, a POVM `{A_i^u}_{u∈V}`
on Alice (`A_i^u⪰0`, `Σ_u A_i^u=I`), put
`β_i^u := Tr_A[(A_i^u⊗I_B)ρ_AB]`.  Then `β_i^u⪰0`,
`Σ_u β_i^u=Tr_A ρ_AB=:H` for every `i`, and the zero-error decoding condition
is exactly `β_i^u β_j^v=0` for distinct messages at confusable vertices (for
PSD operators, orthogonality `Tr(β_i^uβ_j^v)=0` is equivalent to the operator
product being zero).

Conversely, given (Z1)–(Z2), purify `H` to `|ψ>∈H_A⊗H_B` with Bob marginal
`H`; the HJW theorem furnishes POVMs `{A_i^u}` on `A` whose residual operators
are the prescribed `β_i^u`.  Thus the ensemble form is necessary and
sufficient, with arbitrary finite-dimensional shared state and general POVMs.
The shared state may be taken pure (purify on `A`); Naimark dilation may make
**Alice's** POVMs projective on an enlarged `A`, but it does **not** make
Bob's `β_i^u` projections or orthogonal within one message.

### 1.3 Alice-POVM form (and transpose/support caveat)

Assume `r=rank H` and work in a basis diagonalising `H=diag(λ_1,…,λ_r)` (the
Schmidt basis for `|ψ>=Σ_a√λ_a |a>_A|a>_B`).  Then
`β_i^u = H^{1/2}(A_i^u)^T H^{1/2}`, with transposition in this basis.  Inverting
on the support gives `A_i^u = H^{-1/2} \overline{β_i^u} H^{-1/2}` (entrywise
conjugate in the Schmidt basis), and (Z1)–(Z2) are equivalent to
`A_i^u⪰0`, `Σ_u A_i^u = I_r`, and `A_i^u H A_j^v=0` for `i≠j`, `u≍v`.
If `H` is rank deficient, first restrict to `supp(H)`; `H^{-1/2}` means the
inverse square root of `H` on that support, and all effects must vanish on
the orthogonal complement.  A verifier should prefer the basis-covariant `β`
form; if it checks an `A`-form, it must fix the Schmidt basis/transpose
convention.  A single vertex-indexed POVM `{E_g}` with orthogonality on
non-adjacent `g,h` is **not** this problem (it is a different state-weighted /
orthogonal-packing condition) and must be rejected by schema.

### 1.4 Rank-one vectors and frames (multiplicity is required)

Every PSD `β_i^u` admits a finite rank-one decomposition
`β_i^u = Σ_{a=1}^{k_{i,u}} w_{i,u,a} w_{i,u,a}^*` with `w_{i,u,a}∈C^r`
(`k_{i,u}≤r` by spectral decomposition; zero effects have `k=0`).  Conditions
(Z1)–(Z2) are equivalent to the **frame conditions**

> **(F1)** `Σ_{u∈V} Σ_{a} w_{i,u,a} w_{i,u,a}^* = H` for every `i`;
> **(F2)** `w_{i,u,a}^* w_{j,v,b}=0` for all `i≠j`, `u≍v`, all `a,b`.

In matrix form, for each message `i` stack all vectors for vertex `u` as rows
of a block `W_i^{(u)}∈C^{k_{i,u}×r}`; then `β_i^u=(W_i^{(u)})^*W_i^{(u)}`,
`Σ_u (W_i^{(u)})^*W_i^{(u)}=H`, and `W_i^{(u)}(W_j^{(v)})^*=0` for forbidden
pairs.  This is necessary and sufficient because range-orthogonality of PSD
products is inherited by every summand.

**Important caveat about the prior search/verifier ansatz.**
`2026-12-20_alpha-star-c7-sq/checks/povm_search.py` represents a message by a
single `W_i∈C^{49×r}` (one vector `w_i^u∈C^r` per vertex, so each `β_i^u` is
rank ≤1).  Decomposing an arbitrary `β` into rank-one summands increases the
number of effects per vertex; it does **not** generally produce exactly one
summand per vertex or total `≤49` summands per message.  Thus that search
parametrises a **strict subset** of general feasible protocols (still
exact/valid as a sufficient construction), and an acceptance verifier must
accept general PSD matrices or vector lists with arbitrary multiplicities.
Conversely, acceptance must **not** impose `β_i^uβ_i^v=0` within one message
at adjacent vertices; same-message effects may overlap freely (positive
control P2).

---

## 2. The confusability graph `C7 ⊠ C7`

Vertex set `V=Z_7×Z_7` (49 vertices), identified with toroidal coordinates
`(a,b)`, `0≤a,b≤6`.  With cyclic distance
`|x-y|_7 := min((x-y) mod 7, (y-x) mod 7) ∈ {0,1,2,3}`:

```
(a,b) ≍ (c,d)   iff   |a-c|_7 ≤ 1  and  |b-d|_7 ≤ 1      (closed confusability).
```

Equivalently `(a,b)~_strong(c,d)` (`≠`) iff both coordinates are equal or
cyclically adjacent and the vertices are distinct.  The closed neighbourhood
of every vertex is the toroidal `3×3` block `{a-1,a,a+1}×{b-1,b,b+1}`.

| invariant | strong square `C7⊠C7` (correct) | Cartesian `C7□C7` (wrong) |
|---|---:|---:|
| vertices | 49 | 49 |
| degree / open neighbourhood | 8 / 8 | 4 / 4 |
| closed neighbourhood | **9** | 5 |
| unordered edges | **196** (`49·8/2`) | 98 (`49·4/2`) |
| ordered closed confusable pairs | **441** (`49·9`) | 245 |
| diagonal confusable pairs `u=v` | 49 | 49 |
| α | 10 (MILP exact; e.g. `(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)`) | — |

The direct/tensor graph (`both` coordinates adjacent) also has degree 4 and
closed neighbourhood 5 (98 edges).  Strong adjacency is the union of Cartesian
and direct adjacency (`4+4=8` neighbours).  Common confusability bugs:

* using Cartesian adjacency (e.g. `(0,0)` and `(1,1)` are **non**-adjacent in
  `C7□C7` but adjacent in `C7⊠C7`; CE3);
* using open neighbourhood and omitting `u=v` (CE2; self-products
  `β_i^uβ_j^u=0` are required for distinct messages);
* checking only same-vertex pairs and omitting distinct adjacent pairs (CE9);
* using the non-confusable/complement mask, or checking a single POVM with
  orthogonality for non-adjacent vertices;
* using integer differences without mod-7 wraparound (e.g. `(0,0)` and `(6,6)`
  are confusable in the strong square);
* checking only message pairs `(0,j)` instead of all `i<j` (CE1);
* index-order/diagonal mistakes in the vertex list: the verifier should
  construct the mask independently from cyclic distances and assert
  `symmetry`, diagonal ones, row sum 9, edge count 196, and `M[u,v]=M[v,u]`.

A code on `C7⊠C7` therefore requires zero products across **all 110 unordered
message pairs** (`m=11`) and all **441 ordered vertex pairs** (or equivalently
all 196 unordered edges plus 49 self-pairs, both vertex orders covered for
each `i<j`), for `110·441 = 48,510` ordered forbidden products (if only
`i<j` and both vertex orders are checked; `220·441` if both message orders are
also enumerated).  An `m=11` acceptance cannot be inferred from `m=10`;
`α(C7⊠C7)=10` only supplies a 10-message lower bound and does not itself
exclude 11.

---

## 3. Necessary and sufficient data structure for `m=11`

Recommended minimal witness schema (machine-readable):

```
{
  "kind": "povm_code_m11",
  "m": 11,                         // must equal claimed_m and len(messages)
  "graph": "C7_strong_square",     // verifier must build the fixed 49x49 mask
  "r": 12,                         // local/support dimension, integer >= 1
  "H": [[...], ...],               // r x r complex Hermitian PSD, Tr H = 1
  "messages": [                    // exactly 11 messages
    [ {"vertex": [a,b], "effect": [[...],...]}, ... ],  // all 49 vertices;
    ...                                                        missing = 0 allowed only if explicitly zero-padded and counted
  ],
  "provenance": {...}, "hashes": {...}
}
```

* Effects `β_i^u` are `r×r` Hermitian PSD matrices, one per `(message i,
  vertex u)`.  Missing entries may be treated as zero **only if** the verifier
  enumerates exactly the 49 unique `(i,u)` keys, rejects duplicates/unknown
  vertices, and counts the missing ones as zero in `Σ_u β_i^u` and in all
  orthogonality products.
* `H` must be supplied explicitly (or derived as `Σ_u β_0^u`); the verifier
  must then verify `Σ_u β_i^u = H` for **every** `i=0..10` as matrices, `H⪰0`,
  `Tr H=1`.  Never silently rescale a non-unit trace.
* A vector/frame variant is equally acceptable: for each `(i,u)` a finite list
  of vectors `w∈C^r` (possibly empty), with `β_i^u=Σ ww^*` reconstructed and
  checked as above.  Do not require a single vector per vertex.
* A single vertex-indexed POVM (49 effects, no message index) is not sufficient
  data and must be rejected as a schema error.  A shared-state/Alice-POVM file
  may additionally be checked for consistency, but is not needed for the
  minimal `β` witness.

The deterministic predicate is:

```
ACCEPT_EXACT(effects, H) iff
  len(messages)=11, each has 49 unique vertices, all r×r matrices well-formed,
  H⪰0, TrH=1, all β_i^u⪰0,
  for all i: Σ_u β_i^u = H   (operator equality),
  for all i≠j and all u≍_strong v: β_i^u β_j^v = 0   (operator zero).
```

`ACCEPT_NUMERICAL` (float64 candidate) applies the same checks with residuals
and tolerances in §6, and labels the result **numerical candidate only**.

Verification order recommended: schema/count → finiteness/shape → Hermiticity
→ PSD (eigs/Cholesky) → trace normalization → equal completeness (all
messages) → all forbidden products → optional high-precision/exact recheck.
Every failure must be returned with the offending indices and residual.

---

## 4. What is verified exactly versus only numerically

### 4.1 Exact arithmetic (the only route to a "certified exact code")

If entries are exact rationals (`Q`) or Gaussian rationals (`Q(i)`), all
conditions are polynomial equalities/inequalities over `Q`:

* Hermiticity: `X_ij = conj(X_ji)` exactly.
* Equal completeness: exact matrix sums equal `H`; `Tr H = 1` exactly.
* Orthogonality: exact matrix products are the zero matrix.
* PSD: for Hermitian `X`, `X⪰0` over `C` iff the real symmetric `2r×2r`
  matrix `R(X)=[[Re X, -Im X],[Im X, Re X]]` is PSD over `R`.  Test `R(X)`
  exactly by symmetric LDL with pivoting over `Fraction`: any negative diagonal
  pivot fails; a zero diagonal with any nonzero active off-diagonal fails (the
  2×2 principal minor `[[0,a],[a,b]]` has determinant `-a²<0`); a positive
  pivot eliminates the active row/column by exact Schur complement.  This
  handles rank-deficient and zero matrices without tolerance.
* A rational rank-one frame with rational vectors is reconstructed to rational
  `β` matrices and checked exactly by the same predicate.
* `redteam_povm_acceptance.py` implements this and passes P1–P4 exactly
  (including rank-2 effects and multiplicity-2 frames).

If entries involve square roots/algebraic numbers, exact verification needs a
common algebraic number field (or exact real-algebraic arithmetic with
minimal polynomials) or rigorous rational interval enclosures.  It is not
provided by ordinary float eigendecomposition.  A floating-point array,
viewed as binary64 dyadics, *is* an exact rational matrix; exact arithmetic
can compute its exact sums/products, but an approximate numerical witness will
generally not satisfy the exact equalities/zero products.  Exact repair/rounding
(for example into an algebraic POVM with rational frame entries) is a separate
mathematical construction, not a verifier pass.

### 4.2 Numerical verification (float64 candidates)

For general complex matrices only numerical residuals can be checked.  The
verifier must:

* compute in at least float64, symmetrize Hermitian parts consistently for
  eigenvalue checks while separately recording the Hermiticity residual;
* use backward-error-aware PSD thresholds: computed `λ_min` of a Hermitian
  matrix has error `O(r·u·||X||₂)` with `u=2^-53≈1.11e-16`; for `TrH=1` and
  `β⪰0`, `||β||₂≤1`.  A negative eigenvalue below `-τ_psd` is a rejection.
  A value in `[-τ_psd,0)` is precision-limited and must not be reported as
  exact PSD; require high-precision/exact recheck before claiming a code;
* report **both** the maximum-product residual and the aggregate `Fo` residual
  (definitions in §6), with the exact ambiguity resolved rather than reporting
  a single unlabeled "residual";
* never infer exact zero products from `<1e-12` (CE6/CE10): any positive
  tolerance admits a non-code with that residual.  A numerical candidate is
  not a theorem and cannot be reported as a certified `m=11` witness without
  exact/algebraic verification;
* check high-precision/exact values for finalists: binary64 values are dyadic
  rationals, so exact rational recomputation is possible; or recompute in
  extended precision and certify the residual bound with interval/error
  bounds.  Rounding may break exact feasibility; report both the residual and
  the arithmetic status.

### 4.3 Rank deficiency / support

`rank H=1` is legitimate: any classical independent-set code with `H=|0><0|`
is rank deficient.  A verifier must not require `H≻0` or invert `H` numerically
without pseudoinverse/support handling.  WLOG one may compress to
`r=rank(H)` **after** proving all effects are supported on `supp(H)`; for PSD
effects and `Σ_uβ_i^u=H` this is automatic, but on float data one must check
the full matrices or verify `P⊥βP⊥≈0`.  Projecting to `supp(H)` first and then
checking PSD can hide an indefinite block in the nullspace and accept a
non-code (CE11).  Exact `H` may have exact zero eigenvalues; exact LDL handles
zero pivots.  For numerical rank-deficient `H`, report the eigen-gap and do
not call zero eigenvalues strictly positive.

---

## 5. Weak acceptance conditions and explicit non-code counterexamples

All counterexamples below are exact rational matrices constructed in
`redteam_povm_acceptance.py` and recorded in `results.json`; for each, the
"weak" numeric predicate returns PASS, while the strict predicate and exact
verifier reject, with the exact failing condition shown.  Vertices are
`A=(0,0)`, `B=(2,2)`, `C=(4,4)` (pairwise non-confusable), `D=(0,1)` and
`E=(1,1)` (confusable with `A=(0,0)` in the strong square).

| ID | weak predicate that passes | non-code data (exact) | why weak passes / why it is not a code |
|---|---|---|---|
| CE1 | orthogonality checked only for message pairs `(0,j)` | `r=2,H=I₂/2`; msg0: `A:e₁/2,B:e₂/2`; msg1: `A:e₂/2,B:e₁/2`; msg2: same as msg1 | ALL completeness/PSD; msg0⊥msgs1,2; msgs1 and 2 share `e₂` at `A` (product `e₂e₂^*/4≠0`) |
| CE2 | open neighbourhood only (`u≠v` edges; omit `u=v`) | `m=2,r=1,H=1`; both messages `β^A=1` | same-vertex product `1` is forbidden; no distinct-vertex pairs exist so weak checker sees nothing |
| CE3 | wrong graph `C7□C7` (Cartesian) | `m=2,r=1,H=1`; msg0 at `A=(0,0)`, msg1 at `E=(1,1)` | `(0,0)` and `(1,1)` are distinct in Cartesian (nonadjacent) but confusable in strong square |
| CE4 | omit trace normalization `TrH=1` | `m=2,r=1,H=[2]`; msg0 `β^A=2`, msg1 `β^B=2` | all equal-completeness/PSD/products pass; `TrH=2≠1`; silently rescaling hides this |
| CE5 | check only `Tr(Σ_uβ_i^u)=1` per message (equal trace, not operator) | `m=2,r=2,H=diag(1/2,1/2)`; msg0 at `A` sums to `H`, msg1 at `B` sums to `diag(3/4,1/4)` | both traces 1, PSD, A,B nonconfusable so products zero; no common `H`; `Σβ_1≠H` |
| CE6 | accept max product residual `<1e-12` | `m=2,r=1,H=1`; `ε=5·10^-13`; msg0: `A:ε,B:1-ε`; msg1: `A:1` | product at `A` is `5e-13<1e-12`, sums 1, PSD; not a zero-error code |
| CE7 | PSD tolerance `λ_min≥-1e-12` | `m=2,r=3,H=I₃/3`; msg0: `A:diag(1/3,-ε,0)`, `B:diag(0,1/3+ε,1/3)`; msg1: `A:diag(0,0,1/3)`, `B:diag(1/3,0,0)`, `C:diag(0,1/3,0)`; `ε=5·10^-13` | sums exact `H`, products exact zero, trace 1; `β_0^A` has eigenvalue `-5e-13`; loose PSD accepts indefinite effect |
| CE8 | do not enforce `m=claimed_m=11`/count | the valid classical 10-message code passed with `m_expected=11` | only 10 messages; `α=10` code is not an `m=11` code |
| CE9 | check only same-vertex `u=v` products | `m=2,r=2,H=I₂/2`; `A=(0,0),D=(0,1)` adjacent; msg0: `A:e₁/2,D:e₂/2`; msg1: `A:e₂/2,D:e₁/2` | same-vertex products zero; cross pair `A(0)` vs `D(1)`: `e₁e₁^*/4≠0`; also `D(0)` vs `A(1)` |
| CE10 | accept completeness residual `<1e-12` | `m=2,r=1,H=1`; msg0 at `A=1`, msg1 at `B=1-5e-13` | products exactly zero (A,B nonconfusable), PSD; completeness residual `5e-13`; not equal completeness |
| CE11 | compress to `supp(H)` before checking PSD | `H=diag(1,0)` rank 1; msg0: `A=diag(1,-ε)`, `B=diag(0,ε)`; msg1: `C=diag(1,0)`; `ε=5e-13` | full sums exact `H`, products zero (A,B,C pairwise nonconfusable); full `β_0^A` indefinite; on support `P=diag(1,0)` everything is a valid scalar code, so dropping nullspace hides the defect |

Additional logical weak conditions (covered by schema/positive controls, not
all assigned a separate CE):

* **Single vertex-indexed POVM**: a file with only `{E_g}_{g∈V}` and
  orthogonality for non-adjacent `g,h` is not the α* condition; reject by
  schema.  Correct orthogonality is across **messages** at **confusable**
  vertices.
* **Checking only one message's completeness**: an `m`-message code needs
  `Σ_uβ_i^u=H` for each `i`, not just `i=0`.  CE1/CE8 illustrate related
  one-message/missing-message gaps.
* **Same-message orthogonality imposed**: this is an over-strong (false
  negative) rule.  Positive control P2 has a valid scalar POVM where one
  message puts `1/2` at adjacent vertices `A=(0,0)` and `D=(0,1)`; same-message
  outcomes need not be orthogonal.  The verifier must only impose `i≠j`.
* **Rank-one/single-vector-per-vertex restriction**: positive control P3 has
  rank-2 effects `H=I₂/2` at nonconfusable vertices; P4 has two rank-one
  summands at one vertex.  A verifier that insists on one vector per vertex or
  on rank-one effects will falsely reject valid protocols.
* **Requiring `H≻0` / rejecting rank-deficient `H`**: false negative; the
  classical `m=10` code has `H=[1]` (rank 1).  Conversely, mishandling support
  compression gives false positive CE11.
* **Tolerances larger than the claimed gate, or checking `<=` boundary**:
  an exact residual `1e-12` must fail a strict `residual < 1e-12` requirement
  (boundary test B1).  For the scalar example, `R_F=5e-13` passes the literal
  max-product `<1e-12` gate but fails a recommended `1e-13` safety margin
  (B2); its aggregate `Fo=2·R_F=1e-12` meanwhile fails a strict `Fo<1e-12`
  gate (showing why the residual definition must be stated explicitly).  In
  all cases there is always a
  non-code with residual below any positive threshold, so only exact
  arithmetic can certify a code.
* **Aggregate vs max residual conflation**: see §6.  `Fo` (prior search
  objective, squared-overlap sum) is not the same scalar as
  `max ||β_i^uβ_j^v||_F`; state the definition explicitly.

---

## 6. Proposed acceptance criteria and tolerances (tied to `<1e-12`)

Definitions (all matrices `r×r`, `TrH=1`, effects PSD; forbidden index set
`F={(i,j,u,v): i<j, u≍v}` with `u` and `v` ordered over the 441 closed
confusable pairs; 110 unordered message pairs at `m=11`):

```
d_Herm   := max_{i,u} ||β_i^u - (β_i^u)^*||_F  and same for H
λ_min    := min( min_{i,u} λ_min(β_i^u), λ_min(H) )
d_trace  := |Tr H - 1|
d_eq     := max_i || Σ_{u∈V} β_i^u - H ||_F
R_F      := max_{(i,j,u,v)∈F} || β_i^u β_j^v ||_F        (primary max residual)
R_op     := max_{(i,j,u,v)∈F} || β_i^u β_j^v ||_2
Fo       := 2 Σ_{i<j} Σ_{u≍v} Tr(β_i^u β_j^v)           (prior frame-search objective;
                                                           nonnegative for PSD effects)
R_rel    := max over F with min(||β_i^u||_F,||β_j^v||_F) ≥ 1e-12 of
            ||β_i^u β_j^v||_F / (||β_i^u||_F ||β_j^v||_F)
```

For rank-one frames `β_i^u=w_i^u(w_i^u)^*`, `Fo = 2 Σ_{i<j}
||M∘(W_iW_j^*)||_F²` exactly as in `povm_search.py`; for general PSD effects
the displayed trace formula is the natural generalization.  Note `Fo<1e-12`
implies (since `Tr(AB)≥||AB||_F` for PSD `A,B`) each forbidden product has
Frobenius norm `<5e-13`; it is stronger than `R_F<1e-12`.  Report both
quantities and never call either one merely "the residual" without a formula.

### 6.1 Exact certificate (required for status "exact code"/theorem)

All of the following hold exactly in `Q(i)` (or an algebraic number field /
rigorous interval arithmetic):

* `m=11`, 49 unique vertex keys per message, all effects and `H` Hermitian;
* `H⪰0`, `β_i^u⪰0` for all `i,u`, `Tr H=1`;
* `Σ_u β_i^u = H` for every `i=0..10` (operator equality);
* `β_i^u β_j^v=0` for every forbidden tuple (`i≠j`, `u≍v`, including
  `u=v`).

Exact PSD test: `2r×2r` realification + exact symmetric LDL as in §4.1.
Zero eigenvalues/rank-deficient `H` are handled exactly.  A rational/algebraic
rank-one frame reconstructed to exact `β` is checked identically.  No
tolerance is involved.

### 6.2 Numerical candidate gate (float64; **not** a certificate)

Proposed thresholds for `r≤16` (derived from roundoff `u=2^-53≈1.11e-16`
with `O(r·u)` backward error; multiply thresholds by a conservative
`max(1,r/16)` if larger `r` is used, and recompute in extended precision or
exact rational for the final report):

| check | recommended internal gate | hard ceiling / note |
|---|---|---|
| Hermiticity `d_Herm` | `< 1e-13` | reject above; uses full matrix (both directions) |
| PSD `λ_min` | `≥ -1e-13` | reject if `< -1e-13`; values in `[-1e-13,0)` are precision-limited, not exact; exact PSD required for certificate |
| trace `d_trace` | `< 5e-14` | strict; never auto-normalize; if `TrH≠1` reject |
| equal completeness `d_eq` | `< 5e-14` | all 11 messages as operators; strict |
| orthogonality `R_F` | `< 1e-13` internal (10× safety margin) | **must be `< 1e-12`** to claim the campaign numerical gate; boundary `=1e-12` fails; `∈[1e-13,1e-12)` is borderline, require high-precision/exact recheck |
| orthogonality `Fo` | `< 1e-13` internal; **also report `Fo < 1e-12`** | if the campaign's "<1e-12 residual" refers to `Fo`, apply it directly; it implies `R_F<5e-13` |
| relative `R_rel` | report; flag `>1e-8` for pairs with both norms `≥1e-12` | catches tiny-effect artifacts; do not use to erase absolute violation |
| schema | exact count/keys/finiteness/shape/dtype | reject NaN/Inf, wrong shapes, wrong `m`, duplicates, unknown vertices |

All comparisons are **strict** (`<` for residuals; boundary exactly `1e-12`
fails, B1).  For `R_F`, `5e-13` passes the literal `<1e-12` gate but fails
the recommended `1e-13` internal margin (B2; in that scalar example
`Fo=1e-12` exactly, so a strict `Fo<1e-12` gate also fails it); this is
intentional and demonstrates
that numerical acceptance is at best a candidate.  For a fully rigorous
numerical bound, use high-precision/interval arithmetic and add the
backward-error bound to the computed residual; do not report a float64
`λ_min=-1e-13` or residual `8e-13` as an exact code.

Suggested verdict vocabulary for Pod 6:
`CERTIFIED_EXACT_CODE` (exact arithmetic all conditions),
`NUMERICAL_CANDIDATE` (all numeric gates pass, residuals reported, not exact),
`REJECT` (any gate fails; include first failure and residuals).  Only
`CERTIFIED_EXACT_CODE` can support a theorem/proof claim; a numerical
candidate `m=11` would still require exact/algebraic verification before it
could be reported as a certified witness.

### 6.3 Verification cost / selftest guidance

For `m=11`, `r≤16`: 11 messages × 49 effects = 539 matrices; 110 message
pairs × 441 vertex pairs = 48,510 forbidden products (using `i<j` and ordered
`(u,v)`).  Batched computation or exploiting positivity/HS inner products is
feasible; exact `Fraction` checking should be reserved for finalists or small
`r`, since rational denominators grow under elimination.  The verifier should
carry independent graph construction and count assertions, and selftests
should include positive controls P1–P4, counterexamples CE1–CE11, and boundary
tests B1–B2 from `redteam_povm_acceptance.py`.  No positive `m=11` fixture is
included: constructing one would solve `α*(C7⊠C7)=11`; the same generic
predicate is exercised at `m=10` (P1) and at `m=2` with general PSD/frames
(P2–P4), while the `m=11` count check is exercised by rejecting CE8.

---

## 7. Reproduction and captured evidence

Run from this directory with the mandated environment:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  redteam_povm_acceptance.py --out results.json
```

Observed exit status `0`; captured stdout in `run_log.txt`:
- graph: `vertices=49`, `degree_strong=[8]`, `closed_neighborhood_sizes_strong=[9]`,
  `unordered_edges_strong=196`, `ordered_closed_confusable_pairs_strong=441`,
  `alpha_C7_sq=10`, MILP status 0, independent set valid.
- positive controls P1–P4: `exact=True numeric=True` for all four.
- counterexamples CE1–CE11: `weak=True strict_numeric=False exact=False` for
  all eleven.
- boundary B1 (`R_F=1e-12`, strict `<1e-12`): fails as required;
  B2 (`R_F=5e-13`): passes literal max-product `<1e-12`, fails `1e-13`
  internal margin (and its `Fo=1e-12` fails a strict `Fo<1e-12` gate).
- `all_assertions_pass: true`.

**Blockers / open items.** None for the audit deliverable.  The genuinely open
mathematical item remains `10 ≤ α*(C7⊠C7) ≤ 11`: this audit gives a sound
acceptance contract and counterexamples, but no `m=11` witness and no proof
that one cannot exist.  The verifier lead should integrate the exact/numeric
verdict distinction and the corrected data structure (general PSD effects /
vector lists with multiplicity, all 11 messages, full 441-pair strong-square
mask) into `checks/verify_lower_and_quantum.py`.
