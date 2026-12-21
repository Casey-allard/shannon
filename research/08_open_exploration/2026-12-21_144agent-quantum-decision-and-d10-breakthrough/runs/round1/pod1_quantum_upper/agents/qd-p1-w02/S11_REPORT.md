# S11 symmetry analysis of the m=11 degree-4 localizer/NPA model

**Agent:** `qd-p1-w02` (Pod 1, Round 1)
**Tree / task:** `tree-a7e8c2de89848c9d` / `task-35`
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Status:** proved by exact finite-group computation + written verdict. No SDP solve and
**no claim on `alpha*(C7 strong-square)`**; the certified corridor is unchanged.

Artifacts: [`outputs/s11_analysis.json`](outputs/s11_analysis.json),
[`outputs/graph_group_analysis.json`](outputs/graph_group_analysis.json),
[`outputs/s11_moment_decomposition.json`](outputs/s11_moment_decomposition.json),
scripts in [`scripts/`](scripts/), captured logs in [`logs/`](logs/).

---

## 0. Bottom line

There are **two inequivalent objects** that can be called "11 sites", and the answer
depends on which one is meant.

1. **The actual m=11 NPA/clique-localizer model (message labels).**
   The model has **11 messages** `i in {0,...,10}` and **49 vertices** `u in Z7^2` per
   message; a site is `a=(i,u)` (539 sites). `S11` acts on the **message labels only**:
   `sigma: (i,u) -> (sigma(i), u)`. This is an **exact automorphism** of the
   feasibility constraint set and of the degree-4 tracial moment/localizer cone.
   The C7⊠C7 adjacency `u≈v` lives entirely on the 49-vertex factor, which `S11`
   does not move. Therefore the full `S11` is a true symmetry, the true symmetry group
   is `S11 × Aut(C7⊠C7)` of order `11! · 392 = 15,647,385,600`, and symmetrizing over
   it is exact (preserves feasibility/infeasibility and every invariant objective).

2. **A fixed configuration of 11 vertex sites `v_1,...,v_11 in Z7^2`**
   (the reading in the question's parenthetical about different site pairs being
   adjacent/non-adjacent). Here arbitrary `S11` site permutations are **not** a
   symmetry. The true subgroup is
   `{sigma in S11 : CONF(v_a,v_b) = CONF(v_{sigma(a)},v_{sigma(b)}) for all a,b}`,
   i.e. the automorphism group of the labelled confusability pattern (for distinct
   sites, of the induced subgraph of C7⊠C7). For 11 distinct vertices this is always a
   **proper** subgroup of `S11`: explicit configurations below have orders **12, 4 and
   1**; full `S11` occurs only for degenerate multisets supported in one 2×2 clique
   (all pairs confusable).

So: **full S11 is genuine for message relabeling without any averaging trick; it is
false as a symmetry of a generic fixed 11-vertex site configuration, and averaging it
there does not preserve the constraint set.** Full details and exact numbers follow.

---

## 1. Model and exact checks performed

Protocol / moment model (prior w06 definitions, rechecked here from scratch):
`H >= 0`, `A_i^u >= 0` for `i=0..10`, `u in Z7^2`, `sum_u A_i^u = H` for every message
`i`, and `A_i^u A_j^v = 0` whenever `i != j` and `u ≈ v`
(`max(|dx|_7,|dy|_7) <= 1`, equality included). Tracial moments `tau(XY)=tau(YX)`,
Hermiticity `tau(X*)=conj(tau(X))`.

Computed constraint-bijection checks for the generators `(0 1)` and `(0 1 ... 10)` of
`S11` (scripts/s11_moment_decomposition.py):

| family | count | preserved bijectively? |
|---|---:|---|
| sites `(i,u)` | 539 | yes |
| message–clique pairs `(i,Q)`, Q a 2×2 maximal clique | 11·49 = 539 | yes |
| ordered zero-product relations `(i,u,j,v)`, `i!=j`, `u≈v` | 11·10·49·9 = 48,510 | yes |
| normalization rows `sum_u A_i^u = H` | 11 | yes (row `i` ↦ row `sigma(i)`) |
| degree-2 zero-product ideal sanity | all `i,j,u,v` | yes |

Because the zero-product pairs are mapped bijectively onto themselves and `sigma`
fixes every vertex label, the zero-product ideal and every word/localizer
orbit is preserved in every degree.

Graph computations (scripts/s11_group_analysis.py):
`|V(C7⊠C7)|=49`, `|E|=196`, degree 8, closed neighbourhood 9; 49 maximal 2×2 cliques,
no K5; `Aut(C7⊠C7) = (D14 × D14) : S2 = D7 wr S2`, order **392**, verified both by
checking all 392 maps and by exhaustive backtracking (exactly 392 automorphisms);
`alpha(C7⊠C7)=10` (bitmask branch-and-bound with witness); Aut has 1 vertex orbit and
**10 ordered vertex-pair orbits** (3 confusable, 7 non-confusable). `D4(Q0)`, the
stabilizer of `Q0={(0,0),(0,1),(1,0),(1,1)}`, has order 8 and 325 orbit classes on
ordered vertex pairs.

---

## 2. (a) Is S11 an automorphism of the feasibility set?

### 2.1 Message-permutation reading: YES

For every `sigma in S11` the map `A_i^u -> A_{sigma(i)}^u` sends:
- PSD effects to PSD effects and `H` to `H`;
- `sum_u A_i^u = H` to `sum_u A_{sigma(i)}^u = H`;
- the family `{A_i^u A_j^v = 0 : i!=j, u≈v}` to itself (since `sigma(i)!=sigma(j)`
  iff `i!=j`, and `u≈v` is unchanged);
- the site and message–clique localizer families to themselves (the message label is
  the only label changed; vertex labels, cliques and the adjacency pattern are fixed);
- trace cyclicity and Hermiticity to themselves.

The inverse `sigma^{-1}` gives the reverse inclusions, so the implication is an
equivalence. This is a direct automorphism of the feasibility set, **not** something
obtained only after averaging. The full group acting on the model is the commuting
product `S11 × Aut(C7⊠C7)`.

### 2.2 Fixed 11-vertex-site reading: NO in general

For a configuration of sites `v_1,...,v_11 in Z7^2`, the constraint set depends on the
matrix `CONF(v_a,v_b)` (which pairs are equal/adjacent, hence which operator products
vanish). A permutation `sigma in S11` preserves the constraint set exactly when it is
an automorphism of this labelled symmetric 0/1 matrix:

```
sigma is a symmetry  <=>  CONF(v_a,v_b) = CONF(v_{sigma(a)},v_{sigma(b)}) for all a,b.
```

The true subgroup is therefore the pattern automorphism group
`Aut_pattern(v_1,...,v_11) <= S11`, generally much smaller than `S11`.

**Explicit counterexample** (configuration C1 = 4-clique plus 7 other sites, see
`outputs/graph_group_analysis.json`):
`CONF(v_1,v_10)=True` but `CONF(v_0,v_10)=False`. The transposition `(0 1)` maps the
zero-product/orthogonality constraint `P_1 P_10 = 0` to `P_0 P_10 = 0`, which is **not**
a constraint of the fixed-site model. The pattern stabilizer of C1 has order 12
(proper subgroup of `S11`).

Concrete configurations computed:

| config | distinct sites | graph edges / confusable pairs | `|Aut_pattern|` |
|---|---:|---:|---:|
| C1: 4-clique + 7 other sites | 11 | 12 / 12 | 12 |
| C2: reflection-symmetric | 11 | 10 / 10 | 4 |
| C3: generic | 11 | 12 / 12 | **1** (trivial) |
| C4: all 11 sites identical | 1 | 0 / 55 | 11! = 39,916,800 |
| C5: all sites in one 2×2 clique (4 distinct) | 4 | 43 / 55 | 11! = 39,916,800 |

Full `S11` requires `CONF` to be constant on all pairs. For 11 **distinct** sites this
is impossible: all pairs confusable would require a clique of size 11 (max clique is
4), and no pair confusable would require an independent set of size 11 in C7⊠C7
(`alpha(C7⊠C7)=10`). Repeated sites inside one 2×2 clique give the only degenerate
full-`S11` examples, and are not 11 distinct vertex codes.

---

## 3. (b) True symmetry group and the averaging/symmetrization question

### 3.1 True groups

- Message model: **`G = S11 × Aut(C7⊠C7)`**, `|G| = 11! · 392 = 15,647,385,600`.
  The stabilizer of the representative localizer `(message 0, clique Q0)` is
  **`H0 = S10 × D4(Q0)`**, `|H0| = 10! · 8 = 29,030,400`. Keeping only the
  representative `K_0(Q0)` is the prior w06 Hamiltonian reduction; its residual
  symmetry is `H0`, and its PSD blocks are reported below.
- Fixed-site model: **`Aut_pattern(v_1,...,v_11)`** (orders 12, 4, 1 for C1–C3;
  degenerate 11! for C4–C5).

### 3.2 Averaging theorem and what it does/does not preserve

Let `C` be a convex feasible set in a real vector space, `G` a finite group of linear
maps with `g(C)=C` for all `g`, and `c` a `G`-invariant linear objective. Then for any
`x in C` the average `x_bar = (1/|G|) sum_g g.x` lies in `C^G`, is `G`-invariant, and
`c(x_bar)=c(x)`. Hence

```
C = empty  <=>  C^G = empty,          min_C c = min_{C^G} c.
```

So **full S11 averaging is exact for the message model**: it preserves the m=11
feasibility decision and every invariant bound; it neither weakens nor strengthens the
reduced SDP. The restricted variable space `V^G` is the space of orbit sums; its exact
dimension is computed in §4–§5.

Two caveats:
- The natural prior objective `max p = tau(A_a)` for one representative site is **not**
  `S11`-invariant. Feasibility/infeasibility is unaffected, but optimizing `p` over
  invariant moments can give a different value from the unreduced maximum. Use an
  invariant objective (e.g. `sum_i tau(A_i^u)`) or document the mapping to
  `alpha* <= 10`; do not treat a feasible invariant point as an `alpha*` value.
- If `C` is **not** invariant (fixed 11-vertex-site model), averaging over `S11`
  leaves `C`. Replacing constraints by their `S11`-average produces a weaker (larger
  feasible set) relaxation: an infeasibility certificate there is still sound because
  the original `C` is a subset, but feasibility there proves nothing, and the weakened
  model can lose valid exclusions. Full `S11` must never be used as a symmetry of a
  non-degenerate fixed-site model.
- Keeping only one representative localizer `K_0(Q0)` is exact on the `G`-invariant
  moment subspace. On unrestricted moments it omits the other localizers and is a
  relaxation (sound for a Farkas exclusion if infeasible, not for feasibility claims).
  This is precisely why the invariant-moment reduction and the representative
  localizer must be paired.

---

## 4. (c) Isotypic / orbit decomposition of the moment and localizer spaces

Let `V_k` be the complex vector space on nonzero cyclic words of length `k` in the
site operators `A_i^u`, modulo the zero-product ideal and trace cyclicity, for
`m=11`; its real Hermitian dimension equals the complex dimension. The full
unreduced spaces are huge, which is why the orbit reduction matters:

| k | dim V_k (complex = real) | S11 irreps with nonzero multiplicity (λ: mult) | dim V_k^{S11} |
|---:|---:|---|---:|
| 1 | 539 | [11]:49, [10,1]:49 | 49 |
| 2 | 121,275 | [11]:2205, [10,1]:3185, [9,2]:980, [9,1,1]:980 | 2,205 |
| 3 | 29,623,979 | [11]:138425, [10,1]:258377, [9,2]:140728, [9,1,1]:140728, [8,3]:20776, [8,2,1]:41552, [8,1,1,1]:20776 | 138,425 |
| 4 | 10,188,665,795 | [11]:12,914,293; [10,1]:30,089,969; [9,2]:23,529,996; [9,1,1]:23,524,116; [8,3]:6,993,672; [8,2,1]:13,985,384; [8,1,1,1]:6,991,712; [7,4]:643,272; [7,3,1]:1,927,856; [7,2,2]:1,286,544; [7,2,1,1]:1,927,856; [7,1,1,1,1]:643,272 | 12,914,293 |
| total | 10,218,411,588 | 12 irreps, λ_1≥7 (only irreps possible on ≤4 messages) | 13,054,972 |

The 12×56 character table was computed exactly (Frobenius formula, integer
arithmetic) and checked by Schur orthogonality and the hook-length dimension
formula. Isotypic dimensions are `dim(λ) × mult(λ)`; the complete table is in
`outputs/s11_moment_decomposition.json` and embedded in `outputs/s11_analysis.json`.

**Joint `S11 × Aut(C7⊠C7)` orbit decomposition of the tracial moments**
(dim of the invariant subspace per degree; `C_k` trace cyclicity is already
quotiented):

| k | S11×Aut×C_k orbit count | breakdown by message-block shape |
|---:|---:|---|
| 1 | 1 | (1):1 |
| 2 | 17 | (2):10, (1,1):7 |
| 3 | 371 | (3):109, (2,1):208, (1,1,1):54 |
| 4 | 33,784 | (4):3850, (3,1):9856, (2,2):6858, (2,1,1):11485, (1,1,1,1):1735 |
| total | **34,173** raw | |

These independently reproduce prior w03 counts `[1,17,371,33784]` and its shape
breakdown. Applying the prior exact sum-rule ranks `(k=1..4) = (0,1,23,2340)` gives
`34,173 - 2,364 = 31,809` free symmetric parameters (the sum-rule subspace is
`S11×Aut`-invariant, so the quotient inherits the decomposition).

**Localizer word space** `W = span{1} ∪ {A_i^u}`, dim 540:
under `S11` alone, `W = triv^{50} ⊕ std^{49}` (isotypic dims 50 + 490 = 540), and
`W^{S11×Aut} = span{1, H}` has dimension 2.
Under `S11 × Aut`, `C[V]` (the 49-dim vertex permutation module) decomposes into 10
Aut irreps each with multiplicity 1:
`A1_p, E1_p, E2_p, E3_p, A1xE1, A1xE2, A1xE3, E1xE2, E1xE3, E2xE3` of dimensions
`1,4,4,4,4,4,4,8,8,8` (sum 49). Hence `W` has 20 plain blocks:
`triv × A1_p` multiplicity 2, `triv × rho` multiplicity 1 for the other 9,
`std × rho` multiplicity 1 for all 10; the doubled master `K` blocks are
`[4, 2, ..., 2]` (one 4 and nineteen 2's).

For the actual **representative-localizer** SDP the residual symmetry is
`H0 = S10 × D4(Q0)`. The `D4(Q0)` vertex multiplicities are
`(A1,A2,B1,B2,E) = (10,3,6,6,12)` (sum of dims = 49), and the plain/H0 and doubled/K
block orders reproduce prior w06/w03 exactly:

```
plain L blocks (S10 x D4(Q0)):   [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
doubled K master blocks:          [42, 20, 12, 6, 24, 12, 24, 12, 48, 24]
```

(all sums of block orders are multiplicity-space dimensions; the dimension check
`sum dim(lambda) dim(rho) mult = 540` holds).

**4,957-variable K-lift accounting** (independent verification of the prior count):
`392 old degree-3 + 20 X + 1,463 E + 3,082 T = 4,957`. `D4(Q0)` has 325 orbits on
ordered vertex pairs; 5 message categories relative to message 0 give
`5 × 325 = 1,625` H0-orbits of site pairs. E has 162 zero orbits → 1,463 active real
variables; T has 84 zero **complex** orbits → 1,541 active complex = 3,082 real
variables. (Zero counts verified per message category; E zero iff either endpoint is
a nonzero-message site in Q0; T zero iff the right endpoint is.)

---

## 5. (d) Exact invariant-subspace dimensions and interaction with Aut(C7⊠C7)

- **Joint invariant subspace of all degree-1..4 tracial moments:**
  raw dimension **34,173** (`1+17+371+33,784`), and **31,809** after the exact sum-rule
  ranks (0,1,23,2340). These are the exact dimensions to use for the symmetrized
  moment SDP.
- **S11 alone:** trivial-isotypic multiplicities `(49, 2205, 138425, 12914293)` for
  k=1..4, total **13,054,972**.
- **K-lift invariant localizer data:** **4,957** real variables (2,368 fewer than the
  3 zero X orbits and the missing sum-rule/zero-row tightening of prior w01/w09; the
  tighter 4,954-variable/17-X accounting is compatible and unaffected by symmetry).
- **Localizer word space:** `dim W=540`; `dim W^{S11×Aut}=2` (`span{1,H}`);
  `dim W^{H0}=21` (equal to the `triv_10 × A1` block multiplicity; D4(Q0) has
  10 orbits on the 49 vertices of sizes `1,4,4,4,4,4,4,8,8,8`).
- **Interaction with Aut(C7⊠C7):** `S11` (message labels) and `Aut(C7⊠C7)` (49
  vertices, order 392) commute and act on disjoint factors; both are exact automorphisms
  of the m=11 feasibility set. The joint invariants are
  `dim (V^{S11})^{Aut} = dim (V^{Aut})^{S11} = #orbits of S11×Aut` = the dimensions
  above; each `S11`-isotypic component is an `Aut`-submodule, and the joint blocks are
  indexed by `(S11 irrep λ, Aut irrep ρ)`. Fixing `(message 0, Q0)` breaks the group
  to `H0 = S10 × D4(Q0)`, giving the ten K blocks `[42,20,12,6,24,12,24,12,48,24]`.
  In particular, the S11 averaging is **not** compensating for a broken graph
  symmetry: it is an independent exact factor of the symmetry group.

---

## 6. Counterexample checks where S11 fails (fixed vertex sites)

Stored in `outputs/graph_group_analysis.json`:
- **C1** sites and confusability rows; transposition `(0 1)` witness:
  `(1,10)` confusable, `(0,10)` not confusable. Pattern Aut order 12.
- **C2** reflection-symmetric 11 distinct sites; pattern Aut order 4.
- **C3** generic 11 distinct sites; pattern Aut order **1** (trivial).
- **C4** all 11 sites equal: pattern matrix constant True; all 39,916,800 permutations
  preserve the pattern (degenerate multiset).
- **C5** 11 positions in one 2×2 clique: all 55 pairs confusable; 11! permutations
  preserve the pattern (only 4 distinct vertices).
- `alpha(C7⊠C7)=10` with explicit 10-site witness; no K5 (max clique 4). Hence no
  11 distinct vertex configuration has constant confusability pattern.

These are exact finite checks, not numerical evidence.

---

## 7. Precise recommendation for the reduced SDP

1. **Use `S11 × Aut(C7⊠C7)`** (order 15,647,385,600) as the symmetry of the m=11
   degree-4 NPA/localizer model. `S11` permutes the 11 message labels; `Aut(C7⊠C7)`
   acts on the 49 vertices. After fixing the representative localizer
   `(message 0, clique Q0)`, use `H0 = S10 × D4(Q0)` (order 29,030,400).
2. **Never apply `S11` to the 11 vertices of a fixed site configuration.** Only
   `Aut_pattern` (order 12, 4, 1 in the examples; degenerate 11! only for clique-
   supported multisets) is valid there. Generic fixed-site models have trivial site
   symmetry and must retain all 11 labels.
3. **Parameterize the reduced SDP by orbit sums**: raw cyclic moment orbits
   `(1,17,371,33784)`; after the exact sum-rule equalities `(0,1,23,2340)` the free
   invariant parameters are **31,809**. For the minimal clique-localizer lift, use
   the 4,957-variable K-lift invariant subspace (`392+20+1463+3082`), adding the 552
   previously identified zero rows / sum-rule equalities (tighter 4,954-variable
   17-X variant) as prior w01/w09 recommend. Drop the 23 rank-redundant inequalities.
4. **PSD blocks**: in the H0 representative-localizer formulation use the ten doubled
   K master blocks `[42,20,12,6,24,12,24,12,48,24]` (plain H0 blocks
   `[21,10,6,3,12,6,12,6,24,12]`). If instead all message copies are kept with full
   `S11×Aut`, the `W` block multiplicities are those in §4 (20 plain blocks; one 4 and
   nineteen 2's for the doubled K block). No `S11×D4`-type subgroup with a different
   order is justified by the graph; the product with the full order-392 `Aut` is.
5. **Symmetrization is exact only with an invariant feasible set and objective.**
   For the m=11 decision (primal feasibility vs Farkas infeasibility) `S11×Aut`
   averaging preserves the answer and the bound. For a numerical objective use a
   group-invariant one (`sum_i tau(A_i^u)` or an averaged objective), and keep the
   mapping to `alpha* <= 10` explicit (feasibility of the SDP at m=11 = no exclusion;
   infeasibility = exclusion). In the fixed-site reading, `S11`-averaging constraints
   is a weakening and is not a valid symmetry reduction.
6. **For the rational Farkas certificate**, reconstruct the full moment vector from
   orbit variables by assigning one value per `S11×Aut` orbit, expanding the
   representative localizer through the `H0` action with zero orbits set to zero, and
   verifying all original (unreduced) linear equalities and PSD blocks. This is the
   reconstruction map required by `CERTIFICATE_FORMAT.md`; it must be checked on the
   full 4,957-variable lift and the H0 blocks.

---

## 8. Reproducibility and limitations

Run from this directory with the pinned interpreter (CPU only; no installs, no git):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s11_group_analysis.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s11_moment_decomposition.py
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/assemble_s11_analysis.py
```

(Outputs and SHA-256s are recorded in `outputs/s11_analysis.json`;
`s11_moment_decomposition.py` takes ~16 s, `s11_group_analysis.py` ~1–2 s.)

**Limitations / honest notes.**
- The exact sum-rule ranks `(0,1,23,2340)` and the old degree-3 `392` split are
  inherited prior exact results (w01/w03), not recomputed here; this work recomputes
  independently the graph, Aut, orbit counts, S11 characters/decomposition,
  localizer block counts, zero-orbit counts, and the 4,957 accounting.
- The decomposition of `V_k` is for the raw tracial moment space modulo zero
  products/trace cyclicity **before** sum-rule elimination; the quotient's invariant
  dimension (31,809) is exact via the prior S11×Aut-invariant sum-rule ranks. Its
  full per-irrep multiplicities after quotienting by the sum-rule submodule were not
  recomputed here (a possible follow-up).
- The S11×Aut `V_k` dimension is over the raw unreduced space (tens of billions at
  k=4); only the invariant/orbit dimensions are tractable and are the ones reported.
- No SDP was built, solved, or claimed; no `alpha*(C7⊠C7)` bound is asserted.
  Prior read-only materials consulted: `ROUPER_REPORT_R2.md`, prior w01/w03/w06/w09
  outputs; no other new pod's Round-1 outputs were read.
