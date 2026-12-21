# qd-p2-w13 — Non-commuting projective representations and twisted covariance at d=7,8

**Agent:** `qd-p2-w13` (Pod 2, `pod2_quantum_lower`; lead `qd-pod2`)
**Assignment:** non-commuting projective representations and twisted-covariance ansatz at d=7,8.
**Environment:** `CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
(numpy 2.5.4, scipy 1.18.0). No GPU, no installs, no git, no subagents, writes only in this directory.

## Headline

- **No m=11 zero-error ensemble was found; nothing is a `<1e-12` witness.** The best
  Frobenius-metric residual among saved candidates is
  **2.2488515e-5** (`r=7`, `G7 = Z7^2 ⋊ C4` Clifford-direct covariant grid search, `Fo=1.44315`);
  all other candidates are `8.26e-5 … 4.16e-4`. No `povm_code` manifest is prepared and
  `alpha*(C7⊠²) ∈ {10,11}` is unchanged.
- **Exact obstruction (written proof):** at every vertex `u`,
  `Σ_i rank(β_i^u) ≤ rank(ρ) ≤ r`. Hence any **transitive, message-fixing covariant**
  ensemble with `m` nonzero messages obeys `m ≤ rank(ρ) ≤ r`; in particular **no
  m=11 transitive covariant ensemble exists at r=7 or r=8** (or any `r≤10`). This
  kills direct U(7)/U(8) covariance and every transitive covariant ansatz on operators
  of rank 7 or 8 before any numerics.
- **Classification of projective representations and twisted covariance** (exact finite
  computations, `01`/`01b`/`02`): `H²(Z7²,U(1)) ≅ Z7` (flux 0 = commuting characters;
  flux 1..6 = Heisenberg, all six adjoint-equivalent to the regular 49-character
  representation); `Aut(C7⊠2)=Z7²⋊D8` (order 392, vertex-transitive, stabilizer D8);
  only `L ∈ {1, Z2(-I), C4=⟨r⟩}` among the 10 subgroups `L≤D8` lie in `SL(2,7)`, so only
  these are unitarily implementable linear parts for a nondegenerate Heisenberg cocycle
  (det −1 reflections are anti-symplectic). The Frobenius group `Z7⋊Z3` embeds in U(7)
  but cannot act as graph automorphisms of C7⊠2 because `3 ∤ 392`.
- **Twisted (message-permuting) covariance bookkeeping:** for the only non-abelian
  unitary-realizable group `G7=Z7²⋊C4` the possible message-orbit sizes are `{1,2,4}`,
  which gives **zero** rank-budget-feasible m=11 patterns at r=7,8. For `G=Z7²` and
  `Z7²⋊Z2(-I)` the only surviving combinatorial pattern is a 7-orbit plus four fixed
  messages (`[7,1,1,1,1]`, 7 resp. 21 necessary rank-budget patterns); those are not
  excluded by rank counting alone and were **not** turned into an explicit ensemble here.

## 1. Exact definitions and shared metric

Definitions are those of the copied `scripts/c7sq.py` (identical to
`PRIOR/common/c7sq.py`): `V=Z7²`, `u~v` iff both coordinate differences are in
`{−1,0,1} mod 7` (closed-neighborhood confusability on C7 strong-square; 49 sites,
9 neighbours, 441 confusable ordered pairs, 196 edges). An unrestricted
entanglement-assisted ensemble is `ρ=P_r×r≽0, Trρ=1, β_i^u≽0, Σ_u β_i^u=ρ`,
`β_i^u β_j^v=0` for `i≠j, u~v`.

Residual metric = `max(sum_residual, cross_product_fro_max)` with
`sum_residual = max_i ||Σ_u β_i^u − ρ||_max` and
`cross_product_fro_max = max_{i<j,u~v} ||β_i^u β_j^v||_F`.
`scripts/wlib.py::fast_verify` is a vectorised implementation of exactly this metric;
`scripts/05_reaudit_frobenius.py` re-audits all saved candidates with it and
cross-checks `c7sq.verify_ensemble` on every r=7,r=8 candidate (agreement to the last
printed digit). An earlier version of `fast_verify` mistakenly used a max-entry norm;
all reported numbers are the corrected Frobenius values from `05_reaudit.json`.

## 2. Exact structural results (scripts 01, 01b, 02)

### 2.1 Rank-budget lemma (`outputs/01_structure_and_groups.json`)

For every feasible ensemble and each vertex `u`: since `u~u`, the effects
`β_i^u` are pairwise orthogonal PSD matrices (`β_i^u β_j^u=0`, `i≠j`) and sum to `ρ`.
Their ranges therefore form an orthogonal direct sum inside `range(ρ)`, so
`Σ_i rank(β_i^u) ≤ rank(ρ) ≤ r`. If a group `G` acts transitively on `V` and
`β_i^{gu}=U_g β_i^u U_g^*` (message labels fixed), then `rank(β_i^u)` is independent
of `u` and any nonzero message has rank ≥1 at every vertex; hence `m ≤ rank(ρ) ≤ r`.
*Consequence:* no transitive message-fixing covariant m=11 ensemble at r=7,8 (or any
r≤10). The r=1, m=10 classical independent-set calibration was reproduced exactly
(`residual_metric=0`; 10-point independent set listed in the JSON).

### 2.2 Automorphism group and subgroups (`01`/`01b`)

- `|Aut(C7⊠2)|=392`, transitive on 49 sites, stabilizer of a vertex `D8` (order 8);
  `G_aut=Z7²⋊D8`. `D8` has 10 subgroups by order: `1`; five `Z2`
  (`-I` plus four reflections); three order-4 subgroups (`C4=⟨r⟩` with
  `r:(x,y)→(−y,x)` and two `V4`s); and `D8`.
- `D8∩SL(2,7)={1, Z2(−I), C4=⟨r⟩}`: exactly these linear parts are symplectic and
  can be implemented by conjugation with a unitary on a Heisenberg irrep. The
  determinant −1 subgroups (reflections / V4 with reflections / D8) are
  anti-symplectic and would need an antiunitary for a nondegenerate cocycle.
- `Z7⋊Z3` (Frobenius group, order 21) embeds into U(7) as a monomial/permutation
  representation (`02`), but `3 ∤ 392`, so it cannot be a group of graph
  automorphisms of C7⊠2 and cannot be a transitive site symmetry.
- Refined twisted message-orbit bookkeeping (`01b_twisted_bookkeeping.json`):
  possible message-orbit sizes (indices of subgroups of `G=Z7²⋊L`, ≤11) are
  - `L=1` (`Z7²`): `{1,7}`, 7 necessary rank-budget patterns for r=7,8;
  - `L=Z2(−I)`: `{1,2,7}`, 21 patterns;
  - `L=C4` (in SL): `{1,2,4}`, **0** feasible patterns for m=11 at r=7,8;
  - reflection `Z2`/`V4` (not in SL for nondegenerate cocycle): several patterns;
  - `D8`: **0** feasible patterns (no 7-orbit; any 11-partition from {1,2,4,8}
    forces Σ c_j ≥ 11 > r).
  The only rank-budget-allowed twisted patterns are 7-orbit + four fixed/1–2 orbits
  for `G=Z7²` or `Z7²⋊Z2(−I)`. These are necessary combinatorial conditions only;
  no explicit ensemble was constructed.

### 2.3 Twisted Weyl–Heisenberg / cocycle classes (`01`, `02`)

- `H²(Z7²,U(1)) ≅ Z7`: the 7 classes are parametrised by the flux
  `s∈F7`, with `W^{(s)}_{a,b}=X^a Z^{s b}` and commutator phase
  `ω^{s(a'b−ab')}` (verified exactly for all `a,b,a',b'` and all s).
- `s=0`: all Weyl operators commute (abelian characters). `s=1..6`: Heisenberg
  projective reps; the adjoint action on `M_7` has 49 distinct characters in every
  nonzero class, i.e. is the regular representation. The explicit label map
  `(a,b)↦(s a,s b)` proves `Ad^{(s)} ≅ Ad^{(1)}`; hence **changing the flux gives no
  new covariant ansatz at r=49**. (All checks true in `02_projective_reps.json`.)
- The adjoint representation of the Heisenberg group on `M_7` is *abelian* (phases
  cancel), so genuinely non-commuting adjoint actions require a non-abelian `G`.

### 2.4 Metaplectic / Clifford-like normalizer `G7 = Z7² ⋊ C4` (`02`)

- For the flux-1 Weyl operators, Fourier
  `F_{jk}=ω^{jk}/√7` satisfies `F W_{a,b} F^* = ω^{φ(a,b)} W_{−b,a}`; this is the
  order-4 rotation `r:(a,b)→(−b,a)`, with `F²=parity`, `F⁴=I` (all verified,
  `F_AdW_F* = AdW_{Rv}` exact to 1e-9, `ADF` unitary error 6.7e-16).
- `G7` is non-abelian and its 49-dimensional adjoint representation on `M_7` is
  **non-commuting** (`||FX−XF||_max=0.736976`, Ad-commutator norm `0.867767`).
- `⟨r⟩`-orbits on the 49 Weyl labels: `1 + 12×4` (13 orbits); the commutant of the
  adjoint action has dimension 13. Trace `ADF^k = 1` for k=1,2,3.

### 2.5 d=8 (U(8)) (`02`)

- 3-qubit Pauli group: 64 Weyl-Pauli operators, exactly orthogonal in Hilbert–Schmidt
  (`max err 0`), closed up to sign; the adjoint action on `M_8` is the **abelian**
  regular representation of `Z2^6` (again a non-commuting projective rep with abelian
  Ad, the d=8 analogue of Heisenberg).
- 3-qubit Clifford-like generators `H1, S2, CNOT12` act non-commutingly
  (`||H1 CNOT−CNOT H1||=0.7071`, `||S2 CNOT−CNOT S2||=1.4142`; `H1,S2` commute as they
  act on different qubits) and their adjoints permute the 64 Pauli operators
  (monomial/signed permutations, verified).
- `Q8` (2-dim irrep embedded in U(8)), `D8` (1-qubit Pauli X,Z), `Z8` (diagonal
  phases) exist in U(8) (relations/orders verified), but none has order divisible by
  7, so none can act transitively on 49 sites.
- **No Heisenberg-type projective rep of `Z7²` in U(8):** the twisted group algebra
  `C^α[Z7²] ≅ M_7(C)` for a nondegenerate cocycle has only 7-dimensional simple
  modules, so every α-projective representation has dimension a multiple of 7; 8 is
  impossible. An 8-dim projective rep of `G7` with nondegenerate Z7²-cocycle is
  therefore also impossible. With trivial cocycle on Z7², U(8) decomposes into 1-dim
  characters with multiplicities; for the 8-distinct-character monomial rep
  (`two free C4 orbits`) the commutant of `Ad(Z7²)` is 8-dimensional, so any invariant
  ρ satisfies `rank ρ ≤ 8` and `m≤8`. (Multiplicity variants with commutant
  dimension >8 remain a structural caveat; not searched here.)
- `Z7²⋊C4` itself can be embedded in U(8) only by adding a 1-dim block if a genuine
  projective rep is wanted; but a direct sum `7⊕1` is not a projective rep with the
  same cocycle on both blocks (on the 1-block the cocycle is trivial), so the
  adjoint-covariant U(8) route is structurally constrained as above.

## 3. Numerical covariant searches (scripts 03, 04, re-audit 05)

All metrics below are corrected Frobenius values (`outputs/05_reaudit.json`);
`Fo` is the unnormalised covariant objective (0 ⇔ feasible in that ansatz).

| experiment | r | Fo | residual_metric | min eig β | note |
|---|---:|---:|---:|---:|---|
| r=7 Weyl-Heisenberg direct, rank k=1 | 7 | 39.4192 | 4.1649e-4 | PSD | seeds C_i rank1, m=11 |
| r=7 Weyl-Heisenberg direct, k=2 | 7 | 11.0501 | 1.4726e-4 | PSD | |
| r=7 Weyl-Heisenberg direct, k=3 | 7 | 5.72431 | **8.2648e-5** | PSD | best Heisenberg-direct |
| r=7 `G7` (F-invariant) direct, k=2 | 7 | 1.44315 | **2.24885e-5** | PSD | best overall saved; `F C F^*=C` to 2.8e-16 |
| r=7 `G7` direct, k=2/3 | 7 | 1.44315 | 2.24885e-5 | PSD | k=3 same optimum as k=2 |
| r=8 monomial non-commuting rep, rank-one phase | 8 | 45.5977 | 2.9021e-4 | PSD | 8 chars = two C4 orbits; `U_r U_u U_r^*=U_{Ru}` |
| r=49 Weyl-Heisenberg adjoint rank-one, m=10 calibration | 49 | 3.45e-31 | 1.04e-17 | −1.2e-17 | feasible numeric sanity check |
| r=49 Weyl-Heisenberg adjoint rank-one, m=11 best (free p) | 49 | 0.686103 | **1.45964e-4** | −9.9e-18 | 12 L-BFGS trials; uniform p best Fo 0.690035 |

Details:
- All direct-covariance optimisations used analytic-gradient Adam on PSD seed
  factorisations `C_i=V_iV_i^†/||V_i||_F²` (trace 1); the actual Weyl Dlist is
  inverse-closed up to phases and the general gradient formula was verified in a
  finite-difference check (`covopt.py`; initial 03 selftest used a non-inverse-closed
  random Dlist and is not applicable; optimisation results use the actual Weyl set).
- **r=49 ansatz (`04_operator_rankone_covariant.py`):** orthonormal Weyl basis of
  `M_7`, `D_u=Ad_{W_u}` diagonal, common-modulus seeds
  `z_i(a,b)=√p_{a,b} e^{iθ_i(a,b)}`, `β_i^u=(1/49)D_u z_i z_i^† D_u^*`,
  `ρ=diag(p)`. m=10 affine-phase calibration exactly feasible (`Fo 3.4e-31`,
  residual `1.04e-17`). m=11: affine phase baseline with 10-shift independent set plus
  one extra shift has `Fo=1` (one confusable pair); 12 nonlinear L-BFGS-B trials
  (6 uniform-p, 6 free-p) reduce `Fo` only to `0.6861` and residual to `1.46e-4`,
  far above `1e-12`. Best seeds: `outputs/04_r49_best_seeds.npz`; best full
  ensemble arrays (near-candidate, not a code): `outputs/04_r49_best_ensemble.npz`
  (`sha256 2265a32c5fc1bec605045da8ef09e3b16195a28e2a3f7ec57d5ba8fec83b51f5`).
- **r=7/r=8 candidates:** saved seeds/angles in
  `outputs/03_r7_heis_k{1,2,3}_best_seeds.npz`,
  `outputs/03_r7_G7_k{2,3}_best_seeds.npz`,
  `outputs/03_r8_noncommuting_best_theta.npz`. All are PSD near-ensembles with
  sum residual ≤1e-16; none is feasible at `1e-12`.
- **No exact covariant feasibility was found at m=11 in any tested family.**
  The exact structural statements (m≤r; C4 twisted infeasibility; cocycle/group
  classification) are independent of the numerical searches.

## 4. Status, falsifiers, limitations

- **Status:** proved (written proof + finite exact checks) for the rank-budget
  theorem, `Aut`/subgroup/SL(2,7) classification, `H²(Z7²,U(1))` classification and
  adjoint equivalence, `G7` orbit/commutator structure, and the twisted-orbit
  combinatorial bookkeeping. **Numerical** for all covariant searches and
  near-candidates; no m=11 code, no `povm_code` manifest, no claim below `1e-12`.
- **Falsifier for the negative numerical claims:** an explicit feasible covariant or
  general m=11 ensemble with `c7sq.verify_ensemble` residual_metric <1e-12. Saved
  candidates can be independently re-audited with `scripts/c7sq.py` and
  `scripts/05_reaudit_frobenius.py`; the best residual is 2.25e-5.
- **Remaining loophole (combinatorial, not searched numerically):** transitive
  *message-permuting* twisted covariance with `G=Z7²` or `G=Z7²⋊Z2(−I)` and orbit
  partition `[7,1,1,1,1]` (7-cycle from a quotient character plus four fixed messages)
  survives the rank-budget count; the only non-abelian unitary-realizable `G7` has no
  feasible pattern. Exploring those twisted 7-orbit seeds (with `ρ=diag(p)` in the
  Weyl adjoint basis or direct r=7/r=8 matrices) is the natural next step.
- **Not re-run:** the "bounded variant" of a d=8 multiplicity-mononomial operator-space
  search; the only d=8 numerics here are the direct r=8 non-commuting monomial
  covariance search. All outputs are in this agent directory only; prior campaign and
  other pods' round-1 outputs were not read.

## 5. Reproduction

```bash
cd runs/round1/pod2_quantum_lower/agents/qd-p2-w13
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_structure_and_groups.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01b_twisted_bookkeeping.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_projective_reps.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_direct_covariant_search.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_operator_rankone_covariant.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_reaudit_frobenius.py
```

`scripts/wlib.py` (shared fast residual, Weyl/Heisenberg/Fourier, orbit helpers),
`scripts/covopt.py` (analytic-gradient optimisers), `scripts/c7sq.py` (verbatim copy
of prior `common/c7sq.py`) are support modules.
