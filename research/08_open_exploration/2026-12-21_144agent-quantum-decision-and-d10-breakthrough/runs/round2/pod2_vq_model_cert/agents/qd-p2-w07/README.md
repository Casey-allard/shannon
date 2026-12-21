# qd-p2-w07 — Round-2: direct mapping of Round-1 Pod-2 m=11 POVM candidates to explicit moment data and evaluation of the strengthened `V_Q` constraints

**Agent:** `qd-p2-w07` (`pod2_vq_model_cert`, task-42, Round 2).
**Assignment:** map current Round-1 Pod-2 m=11 POVM candidate arrays to explicit
moment data, build `K_V`/`K_0` directly from matrix products, record min
eigenvalues, violated constraints, original `verify_ensemble` residual and
`uniform_dev`, compare via symmetry-reduced moment vector where possible, and
determine whether any candidate satisfies all strengthened constraints or is a
genuine m=11 code.

## Headline

1. **Mapping is exact and direct.** For every explicit candidate we set
   `H := rho`, `A_i^u := beta_i^u` (i=0..10, u∈Z7², 49 vertices), which satisfies
   the protocol form of `VQ_MODEL_INTERFACE.md`:
   `sum_u A_i^u = H`, `A_i^u A_j^v = 0` for i≠j, u~v (up to the candidate's
   residual).  Word matrices are `w ∈ {1} ∪ {A_i^u}` (540 words); `tau(X)=Tr(X)/d`
   with `d = ambient r = rank(rho)` (all 12 candidates have full-rank rho,
   `rank_rho = r`).  `Q0={(0,0),(0,1),(1,0),(1,1)}`, `B_i(Q0)=Σ_{u∈Q0}A_i^u`,
   `V_Q=Σ_i B_i(Q0)`.  We build
   `L_{XY}[w,w'] = tau(w† X Y w')` from explicit matrix products and assemble
   `K_V=[[L_H²,L_HV_Q],[L_V_QH,L_V_Q²]]` and
   `K_i=[[L_H²,L_HB_i],[L_BiH,L_Bi²]]`, 1080×1080 each.
2. **Every explicit matrix candidate automatically satisfies the `V_Q` Gram
   localizer.** Because `K_V` is the Gram matrix of the actual vectors
   `{H w}` and `{V_Q w}` in the positive-definite Hilbert–Schmidt inner product
   `⟨U,V⟩=tau(U†V)`, it is PSD for *any* tuple of matrices — even an infeasible
   near-candidate.  Numerically, across all 12 candidates,
   `min eig(K_V)` lies between `-7.29e-25` and `-2.84e-18`, and
   `min eig(K_0)` between `-1.87e-23` and `-3.64e-19`; **zero eigenvalues below
   `-1e-9`**.  So the strengthened `V_Q` constraint is satisfied (to roundoff)
   by every candidate and is vacuous on explicit matrix ensembles.
3. **No candidate is a genuine m=11 code, and none satisfies the zero-product
   constraints.**  The original `c7sq.verify_ensemble` residual metric is
   `1.638785e-6` (best, w02 r49) up to `3.26358e-5` (Gc r16), while
   `sum_residual ≤ 5.6e-16`; `feasible_numeric_1e-12 = False` for all.  The
   violated protocol constraints are the cross-message zero products
   `beta_i^u beta_j^v = 0` (equivalently moment equalities such as closed-orbit
   `b_d=0`), not the PSD Gram localizers.
4. **Symmetry-reduced moment-vector cross-check (secondary, diagnostic).**
   We built the 4957-vector `x` of the Pod-1 reduced model from representative
   orbit pairs/triples using the prior `clique_localizers.py` definitions and
   evaluated the exported 32 PSD blocks.  The export is sign-correct: at the
   Round-1 SCS probe full `x`, `svec = b - A x` reproduces the prior
   `K_V` union min eig `-0.042622297525739636` (export: `-0.042622297525739775`;
   wrong sign gives `+2.67`).  However, none of the explicit candidates is
   `S_m × Aut(C7²)`-equivariant at moment level (e.g. Gc r16 has
   `p` varying 0.0012395–0.0013086 across sites and X orbit deviations ~1e-9 vs
   mean ~6e-9; w02 r49 message variation `||beta_i-beta_0||_F=6.35e-3`), so
   the representative-orbit `x` only approximates a true reduced moment vector.
   For the 7 candidates tested, `max|E793 x|` is `1.6e-6..6.3e-5`, inequalities
   are satisfied (`ineq44_max_violation=0`), and the reduced VQ block min eig is
   negative `-2.0e-4..-7.5e-3` — a projection/equality-mismatch artifact, not a
   counterexample to the direct explicit-matrix Gram positivity.  The
   symmetry-reduced route is therefore not a faithful positivity test for
   non-equivariant candidate matrices; the direct full-space matrix evaluation
   is primary.
5. **Consequence for Pod 1.**  No Round-1 Pod-2 near-candidate can serve as a
   primal witness for the strengthened m=11 model: they all pass `K_V`/`K_0`
   trivially as explicit matrices but all violate zero-product moment equalities
   by ≥1.6e-6.  The `V_Q` localizer can only cut *abstract* pseudo-moment
   vectors that are not realized by matrices (indeed at the Round-1 SCS
   pseudo-moment `min eig K_V=-0.04262`).  This is consistent with Pod 1's
   reported SCS behaviour and does not alter the `alpha*(C7⊠²) ∈ {10,11}`
   bracket.

## Direct matrix-product results (all 12 candidates)

`res` = `verify_ensemble` residual metric = `max(sum_residual,
cross_product_fro_max)`; `uniform_dev = max_{i,u}||beta_i^u - rho/49||_F`;
`KV`/`K0` = min eigenvalue of the 1080×1080 explicit Gram localizers;
`msgvar` = `max_i ||beta_i - beta_0||_F`.  All candidates have `rank_rho = r`,
`Tr H=1`, `min_eig_rho = 1/r`, `feasible_numeric_1e-12=False`, and zero
eigenvalues of `K_V`, `K_0` below `-1e-9`.

| candidate | r | residual metric | uniform_dev | KV min eig | K0 min eig | msgvar |
|---|---:|---:|---:|---:|---:|---:|
| `w02_rlbfgs_d7_r49_best` | 49 | 1.638785e-06 | 1.267e-03 | -7.286e-25 | -1.870e-23 | 6.35e-03 |
| `w03_lbfgs_gc_d6_cont` | 36 | 2.124408e-06 | 8.230e-04 | -5.245e-20 | -9.969e-24 | 1.77e-03 |
| `w02_rlbfgs_d6_best` | 36 | 2.277418e-06 | 1.096e-03 | -1.356e-24 | -9.341e-24 | 4.70e-03 |
| `w01_pgd_gc_d6` | 36 | 2.736187e-06 | 1.309e-03 | -1.610e-23 | -4.659e-23 | 2.84e-03 |
| `w09_K8_r8_best` | 8 | 2.840272e-05 | 4.933e-03 | -2.844e-18 | -3.644e-19 | 3.43e-02 |
| `w01_canonical_Gc_r16` | 16 | 3.263580e-05 | 5.300e-03 | -4.332e-18 | -2.421e-20 | 5.40e-13 |
| `w03_lbfgs_gc_d5_cont` | 25 | 3.732753e-06 | 1.177e-03 | -3.552e-19 | -2.626e-20 | 1.66e-11 |
| `w02_rlbfgs_d5_best` | 25 | 3.933557e-06 | 1.459e-03 | -3.633e-19 | -5.378e-21 | 3.83e-13 |
| `w01_pgd_cluster_r22` | 22 | 4.789603e-06 | 1.228e-03 | -9.084e-19 | -7.790e-21 | 2.04e-13 |
| `w01_canonical_Gc_d5_r25` | 25 | 1.676129e-05 | 4.564e-03 | -7.981e-19 | -4.479e-22 | 1.15e-12 |
| `w02_rlbfgs_d4_uniform_artifact` | 16 | 6.507705e-06 | 3.293e-10 | -6.099e-18 | -3.345e-20 | 1.18e-16 |
| `w03_polished_d6_uniform_artifact` | 36 | 2.197035e-06 | 3.901e-16 | -7.123e-18 | -3.953e-19 | 2.64e-15 |

Uniform artifacts (last two rows) also pass `K_V` trivially, confirming the
constraint has no discriminating power on explicit matrix tuples.

### Violated constraints (direct explicit matrices)
- `K_V ⪰ 0`: **not violated** for any candidate (min eig ≥ -2.84e-18, roundoff).
- `K_0 ⪰ 0` (and `K_i` by the same Gram argument): **not violated**.
- `L_{H²}`, `L_{V_Q²}`, `L_{(H-V_Q)²}`: PSD by the same Gram construction.
- **Violated:** cross-message zero products `A_i^u A_j^v = 0` for i≠j, u~v
  (`cross_product_fro_max = residual_metric` in `[1.64e-6, 3.26e-5]`), i.e.
  the candidates are numerical near-candidates, not codes.

## Symmetry-reduced moment-vector comparison (diagnostic)

`x` length 4957 = old392 + X20 + E1463 + T3082.  Definitions follow Pod-1
`VQ_MODEL_INTERFACE.md` and prior `lq-p4u-w06` (`clique_localizers.py`,
`npa2_sdp.py`); representative orbit pairs/triples taken from `build_orbits`.
Closed-orbit `b_d` are fixed to 0 in model coordinates (actual values recorded:
e.g. uniform r16 has `b_closed≈1.6269e-6`; Gc r16 `(0,0):3.055e-6,
(0,1):1.356e-6, (1,1):1.391e-6`).  Exported model evaluated with
`svec = b - A x` (`A=-R` sign-corrected export).

| candidate | reduced VQ min eig | `max|E793 x|` | ineq44 viol | direct `K_V` min eig |
|---|---:|---:|---:|---:|
| `w01_canonical_Gc_r16` | -1.948e-03 | 1.404e-05 | 0 | -4.332e-18 |
| `w09_K8_r8_best` | -7.484e-03 | 6.331e-05 | 0 | -2.844e-18 |
| `w02_rlbfgs_d7_r49_best` | -2.000e-04 | 1.600e-06 | 0 | -7.286e-25 |
| `w03_lbfgs_gc_d6_cont` | -3.696e-04 | 2.955e-06 | 0 | -5.245e-20 |
| `w02_rlbfgs_d6_best` | -3.653e-04 | 2.890e-06 | 0 | -1.356e-24 |
| `w01_pgd_gc_d6` | -3.727e-04 | 3.039e-06 | 0 | -1.610e-23 |
| `w02_rlbfgs_d4_uniform_artifact` | -1.852e-03 | 1.464e-05 | 0 | -6.099e-18 |

The reduction is exact only for `S_m × Aut(C7²)`-equivariant moment vectors;
these near-candidates are not equivariant (site/message variations above), and
their representative `x` violates model equalities at `1e-6..1e-5` scale.  The
negative reduced block eigenvalues are therefore expected for the projected
vector and are **not** a claim that the valid `K_V` Gram localizer fails for
explicit matrices.  Validation of the exported blocks on the Round-1 SCS probe
(pseudo-moment, full 4957 `x` from `reduction_map.npz`): VQ union min eig
`-0.042622297525739775` (prior direct full K_V: `-0.042622297525739636`), which
reproduces Pod 1's diagnostic and confirms the export/sign convention.

## Use of prior sources and honesty

- Read-only prior definitions: `PRIOR/common/c7sq.py`; prior `lq-p4u-w06`
  `clique_localizers.py` + `npa2_sdp.py`; Pod-1 Round-2
  `VQ_MODEL_INTERFACE.md` and exported `model/` arrays; Round-1 Pod-2 arrays.
- No modification outside this agent directory; no installs/git/subagents;
  pinned Python with `CUDA_VISIBLE_DEVICES=''`.
- All numbers are numerical diagnostics; no candidate is claimed as a code or
  certificate; no `<1e-12` claim.

## Reproduce

```
cd agents/qd-p2-w07
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_direct_vq_eval.py > outputs/01_direct_vq_eval.log
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_symmetry_reduced_compare.py > outputs/02_symmetry_reduced_compare.log
```

## Artifacts

- `scripts/01_direct_vq_eval.py` → `outputs/01_direct_vq_eval.json/.log`,
  `outputs/candidate_<name>.json` (12), `arrays/KV_eigs_<name>.npy` (12)
- `scripts/02_symmetry_reduced_compare.py` →
  `outputs/02_symmetry_reduced_compare.json/.log`,
  `outputs/reduced_<name>.json` (7), `arrays/x_reduced_<name>.npy` (7)
- `README.md`, `submission.json`
