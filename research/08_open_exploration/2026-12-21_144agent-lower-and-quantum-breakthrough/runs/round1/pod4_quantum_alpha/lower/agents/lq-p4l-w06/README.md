# W06 — Structured / symmetry-adapted ansätze for mid ranks r=6..10 on C7⊠²

Agent: `lq-p4l-w06` (Pod 4 lower half, `pod4_lower`; lead `lq-pod4-lower`;
campaign tree `tree-cf3b9aaf4be9b9c1`).

## Headline

- **No m=11 entanglement-assisted zero-error code was found** in any of the four
  structured/symmetry-adapted ansatz families below (r=6,7,8,9,10), all inside
  the **one-vector-per-site rank-one-β frame ansatz** `W_i ∈ C^{49×r}`,
  `W_i^*W_i = ρ` common, `M ∘ (W_i W_j^*) = 0`. All tested frames have `Fo > 0`.
  These are **numerical** negatives, not impossibility proofs of the full
  problem (the general PSD-β ensemble allows rank > 1 per site; see lead note).
- **Exact restricted-impossibility lemmas** (written proof + deterministic
  finite/combinatorial checks in `scripts/lemmas_exact.py`, outputs
  `outputs/lemmas_exact.json`):
  - **L1 (monomial single-orbit / shifts+phases):** `W_i = D_i P_{a_i} W_0`
    with `D_i` diagonal phases and translation shifts `a_i` forces
    `a_i-a_j ∉ N={-1,0,1}²` for `i≠j`; hence `{a_i}` is an independent set of
    `C7^2`, so `m ≤ α(C7^2)=10`. Pure message shifts
    `β_i^u = β_0^{u-a_i}` are the `D_i=1` case.
  - **L2 (common-covariance / Weyl–Heisenberg–Gabor cap):** if all frames are
    generated from seeds `g_i` by the **same** unitary representation `U_u` of
    the translation group (`w_i^u = U_u g_i`, in particular a common
    Weyl–Heisenberg displacement representation), the diagonal condition at a
    fixed vertex forces `{g_i}` pairwise orthogonal, so `m ≤ r ≤ 10`. The
    full-translation-covariant common-character family (family A) is a special
    case and is therefore provably unable to host m=11 for r≤10.
  - **L3 (full-basis sparse-support rigidity):** let `k_u = #{i: w_i^u≠0}`.
    Always `k_u ≤ r`. If every used vertex is *full* (`k_u=r`), then on each
    confusable connected component of full vertices the present-message set is
    constant of size r and the bases agree up to phases; each message in a
    component gets only one line, so rank(W_i)=r requires i to belong to ≥r
    full components. Double counting `m r ≤ Σ_C |M_C| = c r` gives `m ≤ c`,
    where c = number of components. Different components have no confusable
    edges, so picking one vertex per component is an independent set and
    `c ≤ α(C7^2)=10`. Therefore m=11 with r≤10 **cannot** be full-basis
    sparse: some used vertex must have a genuine hole `k_u ≤ r-1`. This
    generalizes the lead's R2 (r=11 full-support impossible) and R3 (r=10
    one-missing-message constant / impossible) remarks.
- Baseline data: exact `α(C7^2)=10` via HiGHS; confusability mask 49×49,
  441 ones, 196 edges, closed neighborhood 9, confusable graph connected.

## Exact definitions (identical to `lower/common/c7sq.py`)

Vertices `u=(a,b) ∈ Z7²` (49). `M[u,v]=1` iff `u=v` or `a-a', b-b' ∈ {−1,0,1}`
mod 7 (closed neighborhood size 9). Rank-one-per-site frame ansatz:

```
W_i ∈ C^{49×r},  rows (w_i^u)^*,
W_i^* W_i = ρ   for all messages i=0..m-1 (m=11),
M ∘ (W_i W_j^*) = 0   for i≠j,
Fo(W) := 2 Σ_{i<j} ||M ∘ (W_i W_j^*)||_F²   (Fo=0 ⇔ feasible in this ansatz).
```

These are rank-one `β_i^u = w_i^u (w_i^u)^*`; **general PSD `β_i^u` may have
rank >1 per site** (lead note §3; common/c7sq.py docstring), so all negative
results here are restrictions to the one-vector-per-site frame class. No
floating-point candidate is claimed as an exact witness; all residuals are
recorded and best arrays saved.

## Families and results (all deterministic CPU, fixed seeds)

### Family A — fully translation-covariant Fourier/character frames
`scripts/translation_covariant.py` → `outputs/translation_covariant.json`,
`.log`. Common diagonal character basis: `w_i^u[a]=√p_a e^{iθ_ia} χ_{s_a}(u)`
with distinct characters `s_a∈Z7²`, shared `p` (uniform), frame-exact
`W_i^*W_i=49 diag(p)` for every θ. Phase-only optimisation (L-BFGS-B with
analytic gradient; 80 steps, 1 restart, deterministic seed 20261221).
Rank study `outputs/explore_chars.json`: 9×r character evaluation matrix L on
`N={-1,0,1}²`; structured line/box sets and random subsets; generic rank is
full for r≤9, and rank≤9 for r=10. (L2 independently already excludes m=11 in
this family.)

| r | best Fo | note |
|---:|---:|---|
| 6 | 4809.32 | line character set (rank 3), also rank-6 control 6370 |
| 7 | 4213.97 | line set; line(1,2) rank 7 control 5390 |
| 8 | 3548.78 | random rank-7 set |
| 9 | 3179.40 | random rank-8 set |
| 10 | 2745.81 | random rank-9 set |

Parameters: `11 r` real phases (66..110; plus r weights if free — run used
uniform p). `cross_max` large (~1–4), far from feasibility.

### Family B — cyclic Z7-covariant frames (Weyl–Heisenberg/Gabor-adapted direction)
`scripts/hcovariant.py` → `outputs/hcovariant.json`,
`outputs/hcovariant_r7.log`, `outputs/hcovariant_other.log`, arrays
`outputs/hcov_best_r*_d*_s0.npz` (W shape (11,49,r), complex128; hashes in
JSON/manifest). For each direction `t∈Z7²`, vertex decomposition
`u=r_n+m t`; canonical order-7 unitary `U=diag(ω^{e_k})`;
`w_i^u[k]=ω^{e_k m} g_i^n[k]`. Frame-exact block Stiefel parametrization:
for each exponent block q of multiplicity d_q, `M_i^{(q)} (7×d_q)` with
`(M_i^{(q)})^* M_i^{(q)}=I_{d_q}`; then `W_i^*W_i=7 I_r` common. Exponents:
r=6: 0..5; r=7: 0..6; r=8,9,10: repeated block size d=r−6 for exponent 0 plus
six distinct exponents. Projected Adam on product of Stiefel manifolds (polar
retraction, analytic manifold gradient; lr 0.02, deterministic seeds).
r=7: 8 directions, 200 steps → best Fo **596.49** at t=(1,2); r=6,8,9,10:
3 directions {(1,0),(0,1),(1,2)}, 120 steps, seed 20261222.

| r | best Fo | best direction | approximate real parameter count |
|---:|---:|---|---:|
| 6 | 936.87 | (0,1) | 11·6·13 = 858 |
| 7 | 596.49 | (1,2) | 11·7·13 = 1001 |
| 8 | 1639.81 | (1,0) | 11·(6·13+24) = 1122 |
| 9 | 2353.79 | (0,1) | 11·(6·13+33) = 1221 |
| 10 | 3143.15 | (0,1) | 11·(6·13+40) = 1298 |

r=7 log records per direction: (1,0) 652.59, (0,1) 1211.17, (1,1) 784.49,
(1,2) 596.49, (1,3) 964.60, (1,4) 832.85, (1,5) 807.36, (1,6) 836.13.
`frame_max_abs ≤ 1.5e-14` in all saved runs. (The r=7 entries were
reconstructed into the final JSON from the preserved log + `npz` arrays by
`scripts/finalize_outputs.py` after the later run rewrote the JSON; arrays
preserved.)

### Family C — sparse-support orthonormal tight frames (sparse/missing-color ansatz)
`scripts/sparse_orthonormal.py` → `outputs/sparse_orthonormal.json`, `.log`,
arrays `outputs/sparse_best_r*_*.npz` (`W` (11,49,r) plus `supports`).
Each message supported on exactly r vertices with an orthonormal basis scaled
by √λ (λ=1): `W_i^*W_i=I_r`, frame-exact; this generalizes the classical
10-code construction (supports inside a 10-point independent set) and probes
sparse/missing-message patterns. Projected Adam on U(r)^11 (analytic tangent
gradient, lr 0.05, 400 steps, deterministic seeds). Patterns:
`indep_det` = r−1 vertices from the HiGHS independent set I plus 1 extra from
the low-neighborhood outside vertices (2,0),(3,6),(5,1),(6,2);
`cyclic11` = cyclic length-r intervals on I ∪ {(2,0)};
`random0` = random balanced incidence (per-vertex occupancy ≤ r).

| r | indep_det Fo | cyclic11 Fo | random0 Fo | best | real params (U(r)^11) |
|---:|---:|---:|---:|---:|---:|
| 6 | 12.67 | 12.000005 | 29.93 | 12.000005 | 22·36=792 |
| 7 | 13.91 | 14.00 | 31.34 | 13.91 | 22·49=1078 |
| 8 | 15.08 | 16.00 | 30.73 | 15.08 | 22·64=1408 |
| 9 | 14.62 | 18.00 | 33.48 | 14.62 | 22·81=1782 |
| 10 | 14.21 | 20.00 | 30.37 | 14.21 | 22·100=2200 |

All cross_max remain O(0.3–1.0), frame residual ≤2.3e-15. Sparse support
without hole structure performs much worse than the dense warm-start baseline
(lead: best Fo 0.14–0.44 for r=3..8); consistent with L3 requiring a genuine
hole pattern.

### Family D — parameter reductions / baseline analysis
- `scripts/explore_baseline.py` → `outputs/baseline_explore.json`: exact
  α(C7^2)=10 HiGHS independent set, zero conflicts, independent subgroup lines
  (24 non-confusable 1D directions), translation stabilizer trivial.
- `scripts/explore_chars.py` → `outputs/explore_chars.json`: character
  evaluation ranks L_S for lines/boxes/random subsets r=6..10.
- `scripts/lemmas_exact.py` → `outputs/lemmas_exact.json`, `.log`.
- `scripts/finalize_outputs.py` → `outputs/summary.json`,
  `outputs/MANIFEST.json` (sha256 of every output/script, arrays included).

## Saved arrays / manifests
All best arrays are in `outputs/*.npz` with shape/dtype/sha256 recorded in
`outputs/hcovariant.json`, `outputs/sparse_orthonormal.json` and centrally in
`outputs/MANIFEST.json`. `outputs/summary.json` holds best Fo per rank/family.
No candidate has residual `<1e-12`; nothing was sent as a witness candidate.

## Reproduction (from this directory)
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/explore_baseline.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/explore_chars.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/translation_covariant.py --ranks 6,7,8,9,10 --restarts 1 --maxiter 80 --nrandom 6 --seed 20261221 --maxsets 2
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/hcovariant.py --ranks 7 --dirs "1,0;0,1;1,1;1,2;1,3;1,4;1,5;1,6" --steps 200 --restarts 1 --lr 0.02 --seed 20261221
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/hcovariant.py --ranks 6,8,9,10 --dirs "1,0;0,1;1,2" --steps 120 --restarts 1 --lr 0.02 --seed 20261222
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/sparse_orthonormal.py --ranks 6,7,8,9,10 --steps 400 --lr 0.05 --patterns indep_det,cyclic,random --nrandom 1 --seed 20261221
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/lemmas_exact.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/finalize_outputs.py
```
All scripts exited 0 under the mandated environment; no installs, no GPU, no
git, no writes outside this agent directory. Protected paths and other pods'
Round-1 outputs were not read/written.

## Status / falsifiers
- Status: **numerical** (structured searches negative; no witness) plus
  **proved (written proof + finite checks)** restricted-impossibility lemmas
  L1–L3. `alpha*(C7⊠²) ∈ {10,11}` remains open; this seat moved no corridor
  bound.
- Falsifier for the numerical negative claims: an explicit m=11, r∈{6..10}
  frame in one of families A/B/C with residual `Fo < 1e-12` (none found).
- Falsifier for L1/L2/L3: a concrete algebraic counterexample to the stated
  implications (e.g., feasible full-basis sparse m=11 r≤10 configuration would
  refute L3; a pair of confusable shifts δ∈N with nonzero diagonal of
  `W_0W_0*` would refute L1). L1 also relies on exact `α(C7^2)=10` (HiGHS
  exact MILP; also in prior campaigns).
- Closed-bucket avoidance: this is the quantum lower-bound/construction side
  (`alpha*`), not a classical upper-bound proposal. It does not re-propose any
  of the closed Buckets 1–37, `POD1C`, `T4-SHEARER-TC-1118`, or single-vertex
  `P3^⊠d` local-field variance floors; it does not revive the old SCS
  pseudo-moment as a certificate; it respects the allowed unrestricted
  finite-dimensional POVM setting (with ansatz restrictions stated honestly).
