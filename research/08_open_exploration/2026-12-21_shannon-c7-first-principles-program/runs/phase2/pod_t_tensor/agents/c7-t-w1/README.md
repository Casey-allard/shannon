# c7-t-w1 — Phase 2: algebraic geometry on sparse strata, dominance-criterion audit, arithmetic-geometry check

Worker `c7-t-w1` (Pod T Phase 2, task-59, lead `c7-pod-t`). Writes confined to
`runs/phase2/pod_t_tensor/agents/c7-t-w1/`.
Status: **no corridor move; no new positive object.** Exact results: Jacobian ranks at
all exact rational `D4` solution points on the sparse `O20`/`O34` strata and at the 13
Phase-1 exact sparse/structured certificates; none has maps-only rank 64. Hence no sparse
stratum is proved generic-dominant by this method. The only rank-64 witnesses remain the
dense 77-support ones of Phase 1. Correct dominance criteria are stated and the invalid
criteria are recorded. Arithmetic-geometry obstacle carried over unchanged.

Scripts: `scripts/phase2_strata.py` → `outputs/phase2_strata.json`, `.log`. Reproduce with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase2_strata.py`
from `scripts/`.

---

## 1. Dominance criteria — audit and exact statements

Let `L ⊆ C^{7×7×7}` be a linear support stratum (diagonal entries plus a set of off-diagonal
triples; for sparse escapes `dim L = 27` (O20) or `41` (O34)). Let
`Φ(T,A,B,C) = (A⊗B⊗C)T ∈ C^{4×4×4}`, `D4 = Σ_{i=0}^3 e_i⊗e_i⊗e_i`.

**Valid sufficient criterion (maps-only rank 64).** If `T0 ∈ L` and rational maps `A,B,C`
satisfy `Φ(T0,A,B,C) = c D4` with `c ≠ 0` and the derivative in the map variables
```
L_{T0}: (δA,δB,δC) ↦ (δA⊗B⊗C + A⊗δB⊗C + A⊗B⊗δC)T0 ,    C^{84} → C^{64}
```
has rank **64** (mod one large prime suffices, as rank over Q ≥ rank mod p = 64), then by the
implicit function theorem the projection of the incidence variety `{Φ=cD4}` to `L` is a
submersion at `T0`: there is a Euclidean open neighbourhood `W` of `T0` in `L` such that
every `T ∈ W` admits maps with `(A'⊗B'⊗C')T = c' D4 (c'≠0)`, i.e. `D4 ≤ T`, `Q(T) ≥ 4`.
Since `L` is an irreducible linear space over `Q` and the incidence set is algebraic, `W`
is Zariski-open dense; hence `Q(T) ≥ 4` for Zariski-generic `T ∈ L`. This is the *only*
criterion used as a proof. (Mode permutations move the open set between families.)

**Why combined rank `[δT∈L | maps] = 64` is insufficient.** Rank 64 of the joint derivative
of `Φ` with respect to `(T, A, B, C)` only says `Φ` is a submersion at that point (the
incidence variety is smooth). It does **not** say that the projection to `T` is open: for a
fixed `T` the equation must be solved in the map variables, which requires `L_{T0}` itself
to be surjective. Combined rank 64 can occur with maps-only rank `<64` in principle; it does
not certify dominance on an open set of `L`.

**Why `rank([L_T | J]) = rank(J)` / containment tests are tangent-only.** Containment of the
`δT`-directions in the image of the map derivative (an equality of tangent spaces, promoted
by w5 in Phase 1) is a first-order necessary condition at best; it does not control singular
or higher-order branches of the incidence variety. It cannot replace exact surjectivity of
`L_{T0}`.

**w3 O34 Krawczyk.** The Phase-1 w3 `O34_allones` Krawczyk interval argument is
invalid/incomplete per Pod V; it is not used here and no exact `D4` certificate for those
three numeric-only candidates is claimed.

**Empirical note from the exact points below:** at every tested exact solution point
(maps-only rank 40–56), the combined `[δT∈L | maps]` rank equals the maps-only rank; adding
the stratum tangent directions never raised the rank to 64.

---

## 2. Exact Jacobian ranks at exact rational D4 solution points

All computations below are exact: tensors/maps are rational (integers after clearing
denominators); ranks are computed modulo two large primes `1000003` and `1000033` and
agree (`outputs/phase2_strata.json`). Rank 64 mod one prime would certify rank 64 over Q.

### 2.1 The 13 Phase-1 w3 exact sparse/structured `D4` certificates
Reconstructed from `runs/phase1/pod_t_tensor/agents/c7-t-w3/outputs/p1_d4_certificates.json`
(and its `p1_candidates.py`), support `L =` nonzero support of the certified tensor:

| certificate | nnz | support `|L|` | maps-only rank | combined `[δT∈L\|maps]` rank |
|---|---:|---:|---:|---:|
| `T_w4_rank4_P3` | 14 | 14 | 40 | 40 |
| `T_lead_minO_allones` (O20 support) | 27 | 27 | 55 | 55 |
| `T_sparse_edge01` | 13 | 13 | 40 | 40 |
| `T_sparse_cycle7` | 14 | 14 | 50 | 50 |
| `T_sparse_p3_extra14` | 21 | 21 | 56 | 56 |
| `T_sparse_random_P3_8` | 15 | 15 | 40 | 40 |
| `T_sparse_random_P3_12` | 19 | 19 | 42 | 42 |
| `T_sparse_random_P3_16` | 23 | 23 | 53 | 53 |
| `T_sparse_random_P3_20` | 27 | 27 | 54 | 54 |
| `T_sparse_random_77_S357_20` | 27 | 27 | 51 | 51 |
| `T_sparse_random_77_S367_20` | 27 | 27 | 48 | 48 |
| `T_sparse_random_77_S567_20` | 27 | 27 | 53 | 53 |
| `T_cover` | 25 | 25 | 40 | 40 |

All ranks are `< 64`. None of these exact points proves `Q≥4` on an open subset of its
support stratum (the tensors themselves have `Q≥4` by the explicit certificate, but that is
a pointwise statement only).

### 2.2 Exact coordinate-ansatz points inside the O20 / three O34 sparse lattices
For each sparse lattice `L` (lead O20 support; the three O34 supports of w2
`phase1_invariants.json`, families F357/F367/F567), take `W = {0,2,4,6}` and the
coordinate-selection maps `A=B=C=P_W` (`4×7`, rows `e_w^T`). Choose a deterministic rational
`T0 ∈ L` with `T0|_{W^3} = D4` (all seven diagonals = 1, zero on `W^3` off-diagonal triples,
random integers 1..5 on the remaining support entries). Then
`(P_W⊗P_W⊗P_W)T0 = D4` **exactly over Q** (verified entrywise), so this is an exact rational
solution point in `L`. Exact ranks:

| sparse lattice | `dim L` | nonzero `T0` entries | exact `D4` image | maps-only rank | combined rank |
|---|---:|---:|---|---:|---:|
| lead O20 support | 27 | 25 | yes | 47 | 47 |
| O34 F357 | 41 | 39 | yes | 54 | 54 |
| O34 F367 | 41 | 36 | yes | 48 | 48 |
| O34 F567 | 41 | 39 | yes | 56 | 56 |

Trying the other coordinate projections `W ∈ {{0,1,2,3},{1,2,3,4},{0,1,3,5},{0,2,3,5}}`
gives maps-only ranks 40–56 as well (best over random coefficient choices: O20 ≤47,
O34 ≤54–56). A variable-`T` block-indicator ansatz (350 partitions of `[7]` into 4 blocks,
`A=B=` block indicator, solve `C` linearly from the aggregated block sums in `L`) was
searched for exact points; it produced no rank-64 point before the search was stopped (no
claim beyond that).

**Conclusion for sparse strata.** No exact rational `D4` solution point with maps-only rank
64 was found in the O20 or any O34 sparse lattice; the found exact points have rank 40–56.
Therefore the Zariski-open generic-dominance theorem is **not** established on any sparse
stratum; it remains known only on the ambient dense 77-support spaces (Phase-1 witnesses:
lead `dominance_lift.json`, w5 `exact_dominance_witness.json`, w1's independent witness;
64–74 nonzero entries, maps-only rank 64). Sparse escape tensors remain the open locus.

### 2.3 Numerical diagnostics (explicitly not certified)
Binary64 `scipy.optimize.least_squares` searches for maps `A,B,C` with
`(A⊗B⊗C)T = D4` for random rational `T∈L` converged to residuals `1e-9…1e-13`, with computed
numerical Jacobian ranks up to 60 (O20), 59 (O34 F357), 61 (O34 F367), 63 (O34 F567). These
are diagnostics only; no rational point was extracted and nothing is claimed from them.
(The rank-64 threshold is not reached in these runs.)

---

## 3. Arithmetic-tensor-geometry check (carried from Phase 1)

- Every nontrivial cut flattening rank of every sound C7-fitting tensor is `≥4`
  (Stage-34 T2.3 / independent-triple argument).
- The Gaussian cut-integral `I(T;x)` is restriction-monotone, log-additive under tensor
  product, normalised `I(D_I(q);x)=Δ(I) log_2 q`, fails additivity on direct sums, and
  satisfies `I(T;x) ≥ 2Δ(x)` bits, so `Φ_cut(T;x) ≥ 4 > θ` on every sound `T` and every
  placement (including all sparse P3/77 tensors). Directional chains and two-cluster rank
  collapses are `≥4`; the movement/convexity envelope `U` is `≥4` but supermultiplicative
  (not a capacity functional).
- Ordinary compatible geometric systems are degeneration-monotone, hence
  `φ_x(T) ≥ Q~(T) ≥ Θ(C7) > 3.2588407` on sound `T`. `sup P` is the wrong direction
  (largest over systems; capacity needs the infimum `Q~`) and is not evaluable on fitting
  tensors; scored exterior powers give no C7-dominating tensor and no sub-θ certificate;
  entropy/CVZ identity filter fails restriction monotonicity; valuation/p-adic gives no
  spectral point. No new evaluable point in `(3.2588407547, 3.3176672073940954)` was found.
- If `Q(T) ≥ 4` then every admissible `(M1)-(M3)` `H` obeys `H(T) ≥ Q~(T) ≥ Q(T) ≥ 4 > θ`.
  Generic dense 77-support tensors have `Q≥4` by Phase 1; sparse strata remain open.

---

## 4. Files
- `scripts/phase2_strata.py` — exact rank audit of the 13 w3 certificates, exact
  coordinate-ansatz `D4` points in O20/O34 lattices, criteria audit, arithmetic-geometry
  summary, labelled numerical diagnostics.
- `outputs/phase2_strata.json`, `outputs/phase2_strata.log`.
- `README.md`, `submission.json`.
