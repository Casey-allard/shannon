# qd-p2-w07 — d=7 Weyl–Heisenberg / Z7²-covariant ansatz on C7⊠² (m=11)

**Agent:** `qd-p2-w07` (Pod 2, quantum lower construction).
**Assignment:** d=7 Weyl–Heisenberg / Z7²-covariant theory + explicit search for
m=11 zero-error entanglement-assisted ensembles on C7⊠².

## Headline

- **Exact no-go (full Z7² covariance, d=7 and indeed all d=7k for the
  nontrivial projective Weyl cocycle):** no Z7²-translation-covariant m=11
  ensemble exists.  At a fixed site u, `beta_i^u beta_j^u = 0` (`u~u`) forces
  the 11 nonzero PSD matrices to have mutually orthogonal ranges in C^7, so at
  most 7 messages can be nonzero at any site.  Full Z7² covariance is
  transitive on the 49 sites, so every message is nonzero at every site:
  contradiction `11 > 7`.  This argument needs **no** cocycle/representation
  assumption and even allows a different unitary rep `U_g^{(i)}` per message.
  For the projective Weyl rep on C^{7k}, `U_g = D_g ⊗ I_k`, the rank/twirl
  argument strengthens this to **m ≤ 7 for every multiplicity k** (proof below).
- **Explicit full-covariant best near-candidate (infeasible target m=11,r=7):**
  `cross_product_fro_max = 2.2488515083550285e-05`,
  `sum_residual = 2.2205e-16`, `min_eig_rho = 0.142857...`,
  `min_eig_beta = 0.00291545...`, `residual_metric = 2.2488515083550285e-05`.
  `c7sq.verify_ensemble.feasible_numeric_1e-12 = False`.  All three seeded
  rank-1/2/3 runs converge to the same plateau.  **Not a code.**
- **Stabilizer/MUB orbit classification:** 8 stabilizer MUBs (56 states) built
  and verified MUB (`max |overlap|² - 1/7 err = 1.14e-15`).  Weyl-orbit
  rank-one covariant ensembles (beta_i^u = P_{D_u psi_i}/49) are exact POVMs
  with residual ~2.5e-16, but the all-S compatibility clique has size **3**
  (only bases 0,1,2,7 contribute compatible pairs; example clique states
  `[0,2,4]` in the Z basis).  So this orbit family yields a valid exact
  3-message covariant ensemble, nowhere near m=11.  (Mere orthogonality allows
  a clique of 7, matching the local rank bound.)
- **Non-transitive line-subgroup Z7 covariance (symmetry-broken relative to
  full Z7²):** formulated the constrained problem and ran steepest descent
  with an exact PSD sum-rule retraction (gradient relative error 8.76e-8).
  Best over five line directions h=(0,1),(1,0),(1,1),(1,2),(1,3):
  `residual_metric = 3.1879609350405393e-04` at h=(1,1),
  `cross_product_fro_max = 3.1879609350405393e-04`,
  `sum_residual = 4.996e-16`, `min_eig_beta = -5.94e-18`,
  `min_eig_rho = 0.13596...`.  `feasible_numeric_1e-12 = False`.  **No m=11
  code; no <1e-12 survivor.**
- Honest status: `alpha*(C7⊠²)` remains in `{10,11}`.  These are restricted
  covariant numerical negatives + exact covariant no-go, not a general
  non-covariant obstruction.

## 1. Conventions and shared definitions

We use the read-only prior definitions
`PRIOR/common/c7sq.py` (`/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/common/c7sq.py`):
sites `u=(x,y)∈Z7²` (49), confusability `M[u,v]=1` iff both cyclic coordinate
differences are in `{-1,0,1}` (closed neighborhood size 9, 441 ones, 196
unordered non-diagonal edges).  An m-message ensemble is rho≽0 (r×r),
beta_i^u≽0, `sum_u beta_i^u = rho`, `beta_i^u beta_j^v = 0` for i≠j and u~v
(including u=v).  Residual metric = `max(sum_residual, cross_product_fro_max)`.

At d=r=7, clock and shift:

```
X|j> = |j+1 mod 7>,        Z|j> = omega^j |j>,    omega = exp(2*pi*i/7)
D_{a,b} = omega^{(1/2) a b} X^a Z^b,   1/2 = 4 mod 7
```

Verified in `outputs/01_weyl_foundations.json` (all checks <1e-12):

| check | value |
|---|---:|
| X^7=I, Z^7=I errors | 0, 3.96e-15 |
| ZX = omega XZ error | 6.68e-16 |
| D unitarity / D_g^*=D_{-g} errors | 4.66e-15 / 4.13e-15 |
| Tr(D_g^* D_h)=7 delta errors | 1.78e-14 |
| D_g D_h = omega^{<(g,h)>/2} D_{g+h}, `<g,h>=bc-ad`, error | 4.82e-15 |
| D_g D_h = omega^{<g,h>} D_h D_g error | 4.20e-15 |
| (1/49) sum_g D_g B D_g^* = (Tr B/7) I error | 2.84e-14 |
| {D_g} span rank | 49 |
| 8 stabilizer MUB bases, 56 states; max overlap² err from 1/7 | 1.14e-15 |
| generic Weyl orbit size; tight-frame err | 49; 2.78e-16 |
| stabilizer-orbit tight-frame err | 2.78e-17 |

`outputs/01_weyl_foundations.json`, `arrays/weyl_operators_d7.npz`,
`arrays/stabilizer_mubs_d7.npz` are the reproducible receipts.

## 2. Exact covariant no-go (full Z7²)

### Lemma 1 (local rank bound)
For any feasible ensemble and any site u, `beta_i^u beta_j^u = 0` for i≠j
because `u~u`.  For PSD matrices A,B, `AB=0` iff `range(A) ⟂ range(B)`.
Each nonzero PSD matrix has rank ≥1, so at most r messages can have
`beta_i^u != 0` at a fixed site.  For r=7: **at most 7 messages are active at
any site.**

### Theorem 2 (transitive site covariance ⇒ m≤7 at r=7)
Suppose a group G acts transitively on the 49 sites and, for each message i,
there are unitaries U_g^{(i)} with
`beta_i^{u+g} = U_g^{(i)} beta_i^u U_g^{(i)*}` for all g.  (The unitaries may
depend on i; no cocycle or common representation is assumed.)  Since
`sum_u beta_i^u = rho` and Tr rho=1, some beta_i^{u0}≠0; covariance makes
`beta_i^u != 0` for every u.  At any fixed site all m=11 effects are nonzero,
contradicting Lemma 1.  Hence **m ≤ 7**.  This covers:
- the full Z7² translation/Weyl ansatz `beta_i^{u+g}=D_g beta_i^u D_g^*`;
- message-dependent/twisted unitary covariance under a transitive action;
- any choice of local dimension r=7 (and with the local bound, m≤r for any d=r
  if the covariance is transitive and all messages nonzero everywhere).
To host m=11 at r=7 one must break transitivity (partial site supports), e.g.
line-subgroup covariance as in §4.

### Theorem 3 (projective Weyl rep with multiplicity, any r=7k: m≤7)
Let `U_g = D_g ⊗ I_k` on C^7⊗C^k (the unique nontrivial projective irrep of
Z7² with multiplicity k).  Let `beta_i^{u+g}=U_g beta_i^u U_g^*`, B_i=beta_i^0.
1. rho is U_g-invariant; the commutant of {D_g} on C^7 is scalars (verified
   numerically: commutant dimension 1), hence `rho = I_7 ⊗ R` with R≽0,
   Tr R=1/7 (Tr rho=1).
2. Twirling: `sum_u U_u B_i U_u^* = 7 I_7 ⊗ Tr_7(B_i) = rho`, so
   `Tr_7(B_i) = R/7`.
3. `B_i B_j = 0` for i≠j (site u=0, `0~0`), so the ranges are pairwise
   orthogonal.
4. Let `q = rank(R) ≥ 1` (R≠0 since Tr R=1/7).  Since `Tr_7(B_i)=R/7` has
   range `W=range(R)` of dimension q, positivity/Schmidt decomposition gives
   `supp(B_i) ⊆ C^7 ⊗ W`.  Also `rank(B_i) ≥ rank(Tr_7 B_i) = q`.
   Pairwise orthogonal supports give
   `m q ≤ sum_i rank(B_i) ≤ dim(C^7⊗W) = 7 q`, hence **m ≤ 7**.

Checks in `outputs/02_full_z7sq_covariant.json → structural_checks`
(twirl errors 1.6e-14, multiplicity-2 twirl error 4.6e-14, commutant dimension 1).
The trivial-cocycle (abelian character) representation at r=7 is also covered
by Lemma 1/transitivity; message-dependent full-group covariance is covered by
Theorem 2.

### Reduction used for numerics (r=7 irrep)
`rho=I_7/7`, `Tr B_i=1/49`, and the cross conditions reduce to
`B_i D_s B_j = 0` for all i≠j and `s∈S={-1,0,1}²` (9 shifts).  We minimize
`F = sum_{i<j} sum_{s∈S} ||B_i D_s B_j||_F²` over `B_i≽0`, `Tr B_i=1/49`
(projected Adam, PSD projection after each step, exact trace normalization).
All three seed/rank runs converge to the same plateau:
`cross_product_fro_max = 2.2488515083550285e-05`,
`F = 2.5033798877821836e-07`, `sum_residual = 2.22e-16` (see
`outputs/02_full_z7sq_covariant.json → search_runs`).
This numerical floor is consistent with (and not needed for) the exact no-go.
Best arrays: `arrays/full_cov_best_r7_m11_infeasible_target.npz`, manifest
`arrays/full_cov_best_r7_m11_infeasible_target.manifest.json`
(rho sha256 `dd66cabdec58d2a41ad03c0aa529c0f2a29302a31bb435ed096f10ce161a0a43`,
betas sha256 `1f7f9fe3fac30776486fc202fb3b096fccb2800269e4bf6eee50c457998e020e`).
`c7sq.verify_ensemble`: m=11,r=7, `min_eig_rho=0.142857`,
`min_eig_beta=0.00291545`, `sum_residual=2.2205e-16`,
`cross_product_fro_max=2.2488515e-05`, `feasible_numeric_1e-12=False`.

## 3. Stabilizer states, projective lines, MUB orbits

- The 8 lines `H≤Z7²` (vertical `(0,1)` and `(1,s)`, s=0..6) give 8 common
  eigenbases of 7 commuting Weyl operators each (stabilizer MUBs); all pairwise
  overlaps have `|<psi|phi>|²=1/7` to 1.14e-15 (`01` JSON).
- A stabilizer state has Weyl orbit size 7 (its MUB basis, each state repeated
  7 times among the 49 displacements); a generic state has orbit size 49.
  For any pure state psi, `(1/49) sum_u P_{D_u psi} = I_7/7` (tight frame);
  hence each Weyl orbit defines a valid rank-one covariant single-message POVM,
  and a set of representatives `psi_i` gives an m-message covariant orbit
  ensemble iff `|psi_i>` and `psi_j` satisfy
  `<psi_i|D_s|psi_j>=0` for all s∈S, i≠j.
- On the 56 stabilizer states the compatibility graph has:
  - mere orthogonality edges = 141, max clique = 7;
  - all-S compatibility edges = 42, **max clique = 3**, e.g. states
    `[0,2,4]` (Z-basis states `|0>,|2>,|4>`; their pairwise cyclic differences
    avoid `{-1,0,1}`, and `D_s` are monomial shifts for all s∈S).
  Compatible pairs occur only within MUB bases 0,1,2,7 (14,14,7,7 pairs).
- The resulting 3-message orbit ensemble has `verify_ensemble`:
  sum residual 2.498e-16, cross max 0.0, residual metric 2.498e-16,
  `min_eig_rho=1/7`, `min_eig_beta=0`, `feasible_numeric_1e-12=True`.
  It is a genuine small covariant ensemble (and 2-message/1-message subsets
  likewise), **not** an m=11 code.  Saved:
  `arrays/stabilizer_orbit_max_clique.npz` (+ manifest).
  Note `feasible_numeric_1e-12=True` is a numerical statement only; exact
  verification is separate and this 3-message object is not a new bound.

## 4. Non-transitive line-subgroup Z7 covariance (positive try at evasion)

To allow partial site supports (necessary for m>7 at r=7), restrict covariance
to a line `H=<h>` (order 7) with `U=D_h` (7 distinct eigenvalues, diagonalised
as `U = V diag(lam) V^*`).  Writing the 7 cosets as `r_c+H`, any H-covariant
ensemble has `beta_i^{r_c+t h} = U^t B_i^c U^{-t}` with `B_i^c≽0`.  In the
U eigenbasis:
- sum rule: `7 sum_c diag(B_i^c) = rho` (diagonal, independent of i);
- cross: `B_i^c U^tau B_j^d = 0` for i≠j and
  `tau ∈ T_{c,d} = {tau∈Z7 : (r_d-r_c)+tau h ∈ S}` (63 (c,d,tau) triples total,
  sparse: e.g. h=(0,1) gives a 3-diagonal pattern in coset indices).

We optimize the reduced cross objective with steepest descent + backtracking,
projecting each `B_i^c` to PSD and applying an **exact PSD-preserving sum-rule
retraction**: raise each message's diagonal `s_i(a)=7 sum_c (B_i^c)_{aa}` to
`max_i s_i(a)` by adding a nonnegative diagonal matrix to coset 0 (PSD
preserved), then globally rescale so `Tr rho = sum_a max_i s_i(a) = 1`;
equality across messages survives global scaling.  The analytic gradient was
finite-difference checked (rel err 8.76e-8,
`outputs/03_subgroup_z7_covariant.json → gradient_check`).

| h | best residual metric | cross max | sum residual | min eig beta |
|---|---:|---:|---:|---:|
| (0,1) | 3.231473e-04 | 3.231473e-04 | 3.89e-16 | -3.73e-18 |
| (1,0) | 3.192917e-04 | 3.192917e-04 | 8.33e-17 | -4.80e-18 |
| **(1,1)** | **3.187961e-04** | **3.187961e-04** | **5.00e-16** | **-5.94e-18** |
| (1,2) | 3.715535e-04 | 3.715535e-04 | 4.72e-16 | -4.24e-18 |
| (1,3) | 3.754346e-04 | 3.754346e-04 | 9.99e-16 | -3.90e-18 |

Best h=(1,1): `residual_metric=3.1879609350405393e-04`,
`min_eig_rho=0.13596278743704437`, `feasible_numeric_1e-12=False`.
Saved `arrays/subgroup_cov_best_r7_m11.npz` + manifest; full JSON/log in
`outputs/03_subgroup_z7_covariant.json/.log`.  These are numerical
near-candidates only; no m=11 exact code and no <1e-12 survivor.  Line
covariance still leaves a nonconvex hard problem; the search was a short
gradient run (6–7 accepted steps before line-search stall in F), not an
exhaustive or infeasibility proof for H-covariant ensembles.

## 5. Prior-art citations (read-only prior campaign)

- `.../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w06/README.md`
  lines 22–28: lemma L2 "common-covariance / Weyl–Heisenberg–Gabor cap": if
  all frames are generated from seeds by the same unitary rep `w_i^u=U_u g_i`,
  the diagonal condition at a fixed vertex forces `{g_i}` pairwise orthogonal,
  so `m ≤ r`; full-translation-covariant family is a special case.  Lines
  86–114: family B cyclic Z7-covariant rank-one frames, r=7 best `Fo=596.49`
  at `t=(1,2)` (frames, not general PSD beta).  Our Theorem 2 generalizes this
  to arbitrary PSD effects and Theorem 3 gives the stronger `m≤7` for all
  multiplicities of the projective Weyl rep.
- `.../runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/README.md`
  lines 152–158: vertex-transitive covariance lemma `sum_i rank B_i ≤ d`,
  translation-covariant Weyl POVMs on C^7 impossible; `Aut(C7²)=(D14×D14)⋊S2`
  irreducible dimensions `{1,2,4,8}`, so no irreducible Aut-covariant solution
  for d=11..16 (reducible not exhaustively searched).
- Lead relay from `w22`: same prior result summarized; verified directly in
  the two README files above.

## 6. Reproduction

All commands with `CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
from the agent directory:

```
python3 scripts/01_weyl_foundations.py > outputs/01_weyl_foundations.log
python3 scripts/02_full_z7sq_covariant.py > outputs/02_full_z7sq_covariant.log
python3 scripts/03_subgroup_z7_covariant.py > outputs/03_subgroup_z7_covariant.log
```

`02` imports `c7sq` read-only from the prior campaign's `common/`; no files
outside this agent directory were modified.  No sympy/ortools/installs/git;
no `__pycache__` or binaries created.

## 7. Artifacts

- `scripts/01_weyl_foundations.py` → `outputs/01_weyl_foundations.json/.log`,
  `arrays/weyl_operators_d7.npz`, `arrays/stabilizer_mubs_d7.npz`
- `scripts/02_full_z7sq_covariant.py` → `outputs/02_full_z7sq_covariant.json/.log`,
  `outputs/02_full_cov_best_arrays_manifest.json`,
  `arrays/full_cov_best_r7_m11_infeasible_target.npz/.manifest.json`,
  `arrays/stabilizer_orbit_max_clique.npz/.manifest.json`
- `scripts/03_subgroup_z7_covariant.py` → `outputs/03_subgroup_z7_covariant.json/.log`,
  `outputs/03_subgroup_cov_best_arrays_manifest.json`,
  `arrays/subgroup_cov_best_r7_m11.npz/.manifest.json`
- `README.md`, `submission.json`
