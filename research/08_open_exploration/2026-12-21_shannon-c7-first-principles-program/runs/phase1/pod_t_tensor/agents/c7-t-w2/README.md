# c7-t-w2 — Phase 1: 77-support families, monomial degenerations, sparse escape invariants, plain subrank

Scope: exact/computational classification for the three 77-support maximal sound
families `F357={3,5,7}`, `F367={3,6,7}`, `F567={5,6,7}` on `C7` (77 allowed
triples = 49 clique + 28 non-clique extras = two P3 extras orbits), plus P3
(63-support) sparse escape candidates. Writes only under
`runs/phase1/pod_t_tensor/agents/c7-t-w2/`.

Scripts: `scripts/enum77.py` (4-matching enumeration, LP feasibility, integer
weight witnesses, hitting sets), `scripts/phase1_invariants.py` (exact ranks,
entropies, Koszul/slice tensor-rank bounds, exact D4 certificate, numerical
subrank probes). Outputs: `outputs/enum77_results.json`,
`outputs/matchings77_{357,367,567}.json`, `outputs/phase1_invariants.json`.
Exact arithmetic: integer Bareiss over Q, modular Gaussian elimination over
`F_2,F_3,F_5,F_7,F_11,F_13`. Floats only in entropy and labelled least-squares
subrank diagnostics.

---

## 1. The three 77-support families

Mask bits on pairs `(12,13,23)` = `(bit0,bit1,bit2)`. A triple is allowed by
family S iff its closed-adjacency mask is in S.

| family | masks | support | off-diagonal | mode-permutation isomorphism |
|---|---|---|---:|---|
| F357 | {3,5,7} | 77 | 70 | — |
| F367 | {3,6,7} | 77 | 70 | `(0,2,1)` from F357 |
| F567 | {5,6,7} | 77 | 70 | `(2,1,0)` from F357 |

Each family is union of the clique support (mask 7, 49 triples) with two P3
star-centered extra orbits (14 each). The seven sound AND-closed subsets of
possible masks containing the clique mask 7 are {7}, {3,7}, {5,7}, {6,7},
{3,5,7}, {3,6,7}, {5,6,7}; the last three are the three inclusion-maximal
77-support families. All counts and the two explicit mode permutations were
checked exactly.

---

## 2. Monomial `<4> ≤_deg` 4-matching enumeration for 77 support

A 4-matching `D` (4 allowed triples with all 4 coordinates distinct in each
mode) is feasible iff there exist coordinate weights
`w(a,b,c)=α_a+β_b+γ_c` taking value 0 on D and ≥1 (after scaling) on every
other allowed triple. This is exactly the lead/S30 monomial `<4>` degeneration
shape; `E_D := D \ diag` is the set of off-diagonal entries that must be nonzero.

Method for F357 (then transported by mode permutation):
* enumerate all 4-matchings of F357: **90,727**;
* quotient by the support symmetry group `D7 × S2` (vertex dihedral order 14
  times leaf/center swap modes 0↔1): **3,346 orbits**;
* LP feasibility (HiGHS) per orbit representative; every feasible representative
  additionally verified by an exact integer MILP weight witness and exact
  substitution check: **139 feasible reps, 0 witness violations**, i.e.
  `3864 = 139` orbits expanded by symmetry;
* results identical by transport for F367, F567.

| quantity | F357 | F367 | F567 |
|---|---:|---:|---:|
| 4-matchings of support | 90,727 | 90,727 | 90,727 |
| symmetry orbits | 3,346 | 3,346 | 3,346 |
| feasible monomial D (total) | **3,864** | **3,864** | **3,864** |
| D by number of true diagonal triples | {0:2688, 1:1064, 2:112} | same | same |
| unique hyperedges `E_D=D\diag` | 3,752 | 3,752 | 3,752 |
| hyperedge size histogram | {2:112, 3:952, 4:2688} | same | same |
| minimum hitting set of off-diagonals | **36 of 70** | **36** | **36** |
| maximum escape off-diagonal support | **34** | **34** | **34** |

Consequences:
* Generic/dense 77-support **is sealed at ≥4**: any 77-fitting tensor with
  ≥35 nonzero off-diagonal triples contains some `E_D`, hence admits
  `<4> ≤_deg T` and every degeneration-monotone spectral point gives `≥4`.
* Escape supports in 77 have `≤34` nonzero off-diagonal triples (many; sparse
  `≤20` seeds are plentiful).
* Comparison with P3: P3 has 8470 matchings, 56 off-diagonals, minimum hitting
  set 36, maximum escape support 20, and includes 14 singleton hyperedges and
  diagonal-count up to 3. The 77 support has fewer feasible matchings (3864)
  and no singleton hyperedges (minimum hyperedge size 2), but 14 more
  off-diagonals, so the same absolute hitting size 36 leaves escape supports up
  to 34 (vs 20 in P3).

### Hitting set witnesses
`enum77_results.json` stores for each family an explicit 36-element hitting set
`Z` and its 34-element independent complement `O`; we independently verified
that `Z` hits all 3,752 hyperedges and `O` contains no `E_D`.

---

## 3. Sparse escape supports and exact invariants

Exact ranks listed as `(mode0|12, mode1|02, mode2|01)`; all fields tested agree
with Q unless noted. Entropies are identity-basis flattening entropies in bits
(diagnostic). Tensor-rank bounds: `[Koszul/border LB, slice-sum UB]` over Q
(also flattening LB; full Koszul p=0..5 ranks in JSON).

### 3.1 77-specific escape supports

For each family from its 34-element maximal escape support `O34`, we built
`T34` (diag 1 + all 34 off-diagonal entries 1) and a 20-element subset
`O20_extraheavy` (all 12 non-mask-7 extras: 6 of each P3 type + 8 clique triples)
which uses both P3 extra orbits and hence is genuinely 77-specific, not a
single P3 tensor.

| family / tensor | offdiag nnz | exact ranks (Q; F2,F3,..) | entropy bits | Koszul LB / slice UB | LS `<4>` residual |
|---|---:|---|---|---:|---:|
| F357 O34 all-ones | 34 | **(7,7,6)** (all primes) | 2.497799, 2.497799, 2.081858 | 9 / 17 | 4.7e-15 |
| F357 O20 extraheavy | 20 | (7,7,7) | 2.532350, 2.426266, 2.190994 | 10 / 17 | 1.2e-14 |
| F367 O34 all-ones | 34 | (7,7,7) | 2.350619, 1.974024, 2.350619 | 9 / 15 | 8.4e-15 |
| F367 O20 extraheavy | 20 | (7,7,7) | 2.519198, 2.181705, 2.531335 | 9 / 16 | 1.1e-14 |
| F567 O34 all-ones | 34 | **(5,7,7)** (all primes) | 1.813751, 2.410897, 2.410897 | 8 / 15 | 2.8e-15 |
| F567 O20 extraheavy | 20 | (7,7,7) | 2.114140, 2.536897, 2.536897 | 9 / 14 | 4.2e-15 |

Low-rank escape supports inside 77: F357 O34 has flattening rank 6 in mode 2,
F567 O34 has flattening rank 5 in mode 0 (despite not being sealed). Their
Koszul lower bounds are 9 and 8 and slice-sum upper bounds 17 and 15, so tensor
rank is certified only in those intervals. The 20-entry subsets made explicit
here are full rank 7, but lower subsets of O34 are not excluded by the
ranking search; only O34 all-ones was checked for these drops.

### 3.2 Embedded P3 escape supports and w4 rank-4 tensor

| tensor | offdiag nnz | exact ranks | entropy bits | Koszul LB / slice UB | notes |
|---|---:|---|---|---:|---|
| w4 signed rank-4 tensor (P3 and embedded in all three 77 families) | 7 (14 nnz) | **(7,7,4)** Q and F2/F3 | 2.753434, 2.753434, 1.875517 | 7 / 7 | tensor rank **exactly 7**; exact rational `<4> ≤ T` below |
| w4 support, all-ones signs | 7 | (7,7,4) | 2.753434, 2.753434, 1.875517 | 7 / 7 | tensor rank exactly 7 |
| lead P3 minimal escape O20 all-ones | 20 | (7,7,7) | 2.473297, 2.309231, 2.177536 | 8 / 12 | same tensor embeds in each 77 family (mode perms); exact ranks (7,7,7) in 77 too |

### 3.3 Exact rational `D4 ≤ T` certificate for w4 rank-4 tensor

Tensor (P3-fitting, supported on `a=b`):
`T[a,a,c]=F[c][a]` with the 14 nonzero entries recorded in
`phase0/.../c7-t-w4/outputs/tensor_p3_rank4_Q4.json`; entries include
`F[0][0]=1,F[0][1]=-1,F[1][0]=-1,F[1][1]=1,F[2][2]=1,F[2][3]=-1, ...`.

**Exact certificate** (verified by exact Fraction contraction, and valid in all
three 77 families because the tensor is contained in each family up to mode
permutation):
`A = B = C = P_{0,2,4,6}`, the coordinate projection onto `{0,2,4,6}`
(4×7 matrix with 1 at (i, [0,2,4,6]_i)). Then
`(A⊗B⊗C) T = ⟨4⟩` exactly: diagonal entries all 1 and all off-diagonal entries
0. Hence `Q(T) ≥ 4`. Flattening rank 4 across mode 2 gives `Q~(T) ≤ 4` (and
tensor rank 7 with flattening rank 7 gives rank exactly 7), so
`Q(T)=Q~(T)=4` for this sparse escape tensor.

For the other sparse candidates (F357/F367/F567 O34 and O20 all-ones,
lead P3 O20), least-squares searches for `<4>` restriction maps converge to
max residuals `≤1.2e-14` (see table), strongly indicating plain `Q(T) ≥ 4`
over R/C, but no exact rational maps were extracted and these are **not**
proofs. No sparse candidate with `Q(T)=3` was found.

Externally cross-checked (not duplicated here): w3 (`c7-t-w3/outputs/p1_d4_certificates.json`) has explicit exact rational D4 certificates for 13 candidates including `T_w4_rank4_P3` (matches our coordinate projection), the lead-minimal O20 all-ones tensor (`T_lead_minO_allones`, offdiag 20, exact Q>=4), `T_cover`, a P3 sparse tensor `T_sparse_edge01` with ranks `[6,6,6]`, and random sparse P3/77 tensors of sizes 15,19,23,27 including all three 77 families. Their exact certificates establish `Q(T)>=4` for those sparse candidates. Our F357/F367/F567 O34 and O20-extraheavy all-ones tensors are distinct from the w3 random candidates, so for them only the numerical residual is reported here.

The lead's generic dominance result (maps-only Jacobian rank 64 at exact
witnesses for F357 and F567, mode permuted to F367) proves `Q(T) ≥ 4` for
generic tensors in all three 77 families; sparse special tensors such as
`T_cover` and the w4 rank-4 tensor are singular for that dominance test, so
the exact projection certificate above is the needed direct sparse witness for
the rank-4 tensor. The remaining all-ones sparse supports need either rational
certificates or a different sparse infeasibility/dominance argument.

---

## 4. Honest limitations

* Monomial matching enumeration used floating HiGHS LP for filtering, but every
  accepted orbit representative (139/139) was re-certified with an exact
  integer weight witness; the infeasible status of the other 3207 orbit reps is
  LP-certified but not accompanied here by exact Farkas duals.
* Escape-support classification is by hitting-set threshold and explicit
  maximal complement; not all maximal escape supports were enumerated up to
  symmetry, and not all subsets ≤20 were individually ranked (we used explicit
  O20 extraheavy and O34 representatives; subsets of O34 are automatically
  escape).
* Exact `D4` restriction maps are supplied only for the w4 rank-(7,7,4) tensor
  (and follow for its embeddings in all 77 families). Other sparse candidates
  have only numerical least-squares evidence for `Q(T) ≥ 4`.
* Tensor rank for O34/O20 supports is bounded (`Koszul LB` and `slice-sum UB`
  as in table); exact tensor rank is known only for the w4 rank-4 tensor
  (rank 7) and T_cover (rank 4).
* No new upper bound on `Theta(C7)` and no `Q~(T)<theta` certificate was
  obtained.
