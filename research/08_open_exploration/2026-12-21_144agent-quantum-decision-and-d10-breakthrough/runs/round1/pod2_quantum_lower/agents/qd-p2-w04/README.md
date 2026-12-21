# qd-p2-w04 — Alternating projections / Dykstra / Douglas–Rachford for general PSD beta ensembles (m=11, C7⊠²)

**Agent:** `qd-p2-w04` · **Pod:** `pod2_quantum_lower` · **Round:** 1
**Assignment:** alternating projections / Dykstra / Douglas–Rachford splits for general PSD beta ensembles, primarily on the corrected GNS Gc r=16,25,36 seeds and the d=6 lead, plus low ranks r=3..12, at m=11.

## Verdict (honest)

- **No m=11 zero-error ensemble was found. No candidate reaches `<1e-12`; `alpha*(C7⊠²) ∈ {10,11}` is unchanged.**
- Best new residual from an AP/Dykstra/DR run that **improves its own seed**: **Gc r=36 AP-z (η=1, top-1 z-map), 4 iterations: 1.06043e-5** (seed Gc r=36 = 1.17431e-5, 9.7% lower). Gc r=25 AP-z: **1.54081e-5** (seed 1.67613e-5, 8.1% lower); Gc r=16 AP-z: **3.18889e-5** (seed 3.26358e-5, 2.3% lower). All are ~7 orders above 1e-12.
- Lowest absolute residual among arrays saved here is **2.55065e-6** (`final_d6lead_r36_ap_z_eta05_best.npz`), which is **worse** than its prior seed (W06 polished d=6 lead r=36, 2.50934e-6). No prior near-candidate was beaten.
- Low-rank r=3..12 AP-z / DR-z runs all **worsened** their seeds; Dykstra-like corrections worsened; full-support range projection annihilated; damped full-support projection returned to the seed; pairwise spectral splitting destroyed the near-feasible state; rank truncation worsened monotonically; frame-based AP did not beat full-PSD seeds (and generally did not beat its initial frame after metric bug fix).
- All saved arrays are **numerical near-candidates only**, not `povm_code` witnesses; no manifest was emitted.

## Corrected GNS Gc seeds (newly generated, read-only inputs)

Formula (`scripts/gen_gc_seeds.py`): with top-r PSD truncation `E`, eigenvalues `lam` of the degree-3 SCS p=0.0005 pseudo-moment `M2`, and site-(0,0) localizer `L0`,

`G_i^u = diag(1/sqrt(lam)) * E[newidx(i,u)]^T L0 E[newidx(i,u)] * diag(1/sqrt(lam))`

(the permutation is **not** applied to `L0`; this matches prior W07 `G_direct` at r=16). Normalized as `rho=H0/Tr(H0)`, `beta_i^u=G_i^u/Tr(H0)`, `H0=sum_u G_0^u`.

| seed | r | Tr H0 raw | residual metric | min eig beta | min eig rho |
|---|---:|---:|---:|---:|---:|
| `outputs/seeds/gc_r16_d4.npz` | 16 | 0.459881769982 | 3.263580081e-5 | +2.5809e-6 | +0.018808 |
| `outputs/seeds/gc_r25_d5.npz` | 25 | 0.722330488805 | 1.676129152e-5 | -2.7632e-6 | +0.011974 |
| `outputs/seeds/gc_r36_d6.npz` | 36 | 1.040515482385 | 1.174309160e-5 | -1.9253e-6 | +0.008313 |

The r=16 Gc value agrees with prior lead/W07 (3.263580e-5); r=25 and r=36 corrected-conjugation Gc seeds were not previously saved in the prior campaign. r=25/r=36 have tiny negative min eig beta (~-2e-6) before projection (not PSD as-is).

Prior d=6 lead seed used for the short refinement: `lq-p4l-w06/outputs/arrays/polished_d6.npz`, residual **2.509345e-6**, min eig beta -8.19e-19, min eig rho +3.47e-17.

## Methods implemented (`scripts/apdr_lib.py`, `scripts/run_final.py`)

State `B = (beta_i^u)` shape (11,49,r,r). `rho` implied by `rho = sum_u beta_i^u`.

- **C1 PSD**: batched Hermitian eigclip `proj_psd`; rank-truncated `proj_psd_rank`.
- **C2+C4 equal sums + trace 1**: exact affine projection `affine_exact` (identity shift) and prior-style trace-normalizing retraction `affine_scale`; `proj_Q` alternates PSD and affine.
- **C3 orthogonality** (nonconvex):
  - `orth_support_kill`: Jacobi projector onto the span of all neighbor ranges, `beta -> (I-Q) beta (I-Q)`.
  - `zmap(top, eta)`: soft W02-style eigenvalue-weighted forbidden aggregate `F_i^u = sum_{j!=i} sum_{v~u} beta_j^v`, remove top-k eigendirections of `F` by congruence, damped by `eta`.
  - `pairwise spectral split`: in eigenbasis of `A+B`, keep `A' = diag(max(a-b,0))`, `B' = diag(max(b-a,0))` per pair, as a Gauss–Seidel sweep.
  - `frame_orth_sweep`: exact nearest orthogonal pair of complex vectors (`vector_orth_project`, analytic 2×2 eig) for W rows.
- **Algorithms**: `ap_z` (cyclic relaxed projections), `dr_z` (Douglas–Rachford between Q and z-map, λ=0.7), `dykstra` (Dykstra-like corrections for PSD, affine, z-map), `frame_ap` (pairwise orth + polar equal-Gram projection `frame_gram_project`).
- Residuals tracked per iteration in `outputs/final_results.json` and probe JSONs; authoritative verification is `c7sq.verify_ensemble` (all saved final arrays re-verified in `outputs/verified_final_arrays.json`).

## Main AP-z / DR-z results on corrected Gc seeds

Verified with shared `c7sq.verify_ensemble`:

| run | r | seed residual | best residual | iterations | min eig beta | min eig rho |
|---|---:|---:|---:|---:|---:|---:|
| Gc r16 AP-z η=1.0 top1 | 16 | 3.26358e-5 | **3.18889e-5** | 5 | -2.60e-18 | +0.020870 |
| Gc r16 AP-z η=0.3 top1 | 16 | 3.26358e-5 | 3.27459e-5 | 0 | +8.61e-6 | +0.018856 |
| Gc r16 DR-z λ=0.7 | 16 | 3.26358e-5 | 3.20203e-5 | 14 | -2.27e-18 | +0.019690 |
| Gc r25 AP-z η=1.0 top1 | 25 | 1.67613e-5 | **1.54081e-5** | 4 | -2.36e-18 | +0.012415 |
| Gc r25 AP-z η=0.3 top1 | 25 | 1.67613e-5 | 1.68002e-5 | 0 | -5.14e-19 | +0.012036 |
| Gc r25 DR-z λ=0.7 | 25 | 1.67613e-5 | 1.68435e-5 | 9 | -6.22e-19 | +0.012231 |
| Gc r36 AP-z η=1.0 top1 | 36 | 1.17431e-5 | **1.06043e-5** | 4 | -9.33e-10 | +0.008480 |
| Gc r36 AP-z η=0.3 top1 | 36 | 1.17431e-5 | 1.17534e-5 | 0 | -3.43e-9 | +0.008326 |
| Gc r36 DR-z λ=0.7 | 36 | 1.17431e-5 | 1.17651e-5 | 7 | -7.47e-11 | +0.008375 |
| prior d6 lead r36 AP-z η=0.5 | 36 | 2.50934e-6 | 2.55065e-6 | 0 | -2.40e-19 | +3.36e-17 |
| low r5 Dykstra-like | 5 | 3.72578e-5 | 5.20728e-5 | 0 | -1.65e-8 | +0.133 |
| Gc r16 Dykstra-like | 16 | 3.26358e-5 | 3.33403e-5 | 1 | -1.31e-18 | +0.0191 |

Interpretation: η=1 top-1 z-map gives modest, finite-step gains on dense corrected-Gc seeds (minimum at iterations 4–5, then residual rises again); damping η=0.3 gives negligible change; DR-z gives only a small gain at r=16 and slightly worsens r=25/r=36; d6 lead was not improved; Dykstra-like corrections freeze/worsen. `min_eig_beta ~ -1e-18` entries are numerical PSD zero; r=36 Gc best has -9.33e-10 (within a 1e-9 PSD tolerance but not strictly PSD). No run approached `<1e-12`.

Saved best arrays: `outputs/arrays/final_gc_r16_ap_z_eta10_best.npz`, `final_gc_r25_ap_z_eta10_best.npz`, `final_gc_r36_ap_z_eta10_best.npz`, plus all other method/rank/frame arrays listed in `outputs/verified_final_arrays.json`.

## Low ranks r=3..12

Seeds: r3/r5/r9..r12 from prior W08 improved arrays; r4/r6/r7/r8 from prior W05 `A,lam` conversion (`beta=diag(sqrt(lam)) A diag(sqrt(lam))`); verified baselines r3 8.0555e-5, r4 6.6485e-5, r5 3.7258e-5, r6 9.0018e-5, r7 8.0154e-5, r8 1.4699e-4, r9 1.5813e-5, r10 1.4903e-5, r11 1.1931e-5, r12 1.0597e-5.

All AP-z (η=1.0 and 0.5) and DR-z (λ=0.7, 8 steps) runs on r=3..12 **worsened** their seed; best values per rank were at iteration 0 or were worse than seed (e.g. r5 AP-z η=0.5 4.1466e-5, DR-z 4.5655e-5; r12 AP-z η=0.5 1.1145e-5, η=1.0 1.2116e-5, DR-z 1.1713e-5). Full table in `outputs/final_results.json` (`outputs/logs/run_fix_final.log`).

## Probes and why AP/Dykstra/DR does not lower the floor

- **Probe 1 (`outputs/probe1.json`)** — hard range-support projection (`orth_support_kill`, η=1): kill ratio 0.0 on dense seeds; the neighbor spans cover the whole local space, so `(I-Q) beta (I-Q) = 0` (r5 snapped to 4.37e-3 after numerical renormalization; r16 Gc to 2.07e-4). With η=0.5 the state only scales/returns to the seed (r5 3.7258e-5, Gc r16 3.2636e-5).
- **Probe 2 (`outputs/probe2_r5.json`)** — r=5 prior W05 cplx seed 3.72578e-5: AP-z top1 best 5.207e-5, top2 7.834e-5, top1 η=0.5 best 4.1465e-5, rank-cap 1/2 1.54e-4/6.57e-4; DR-z best 4.4222e-5; long iterations diverge to ~1e-2. All worse than seed.
- **Probe 3 (`outputs/probe3_r5.json`)** — pairwise spectral-split sweep first sweep destroys the near-feasible state: best 3.2856e-3 (~88× worse), raw cross oscillates up to ~0.47.
- **Rank truncation** of Gc seeds (keep top-k eigenvalues per effect, then project back): worse monotonically (Gc r16 k=1 5.61e-4 … k=8 4.46e-5 vs seed 3.26e-5; r25 k=8 2.88e-5 vs 1.68e-5; r36 k=8 3.59e-5 vs 1.17e-5). The near-feasible seeds rely on dense full-rank PSD effects with small products, not on disjoint low-rank supports.
- **Frame-based AP** (W rows, equal Gram): standard W rows are rank-1-per-site, while the PSD seeds have rank up to r; frame residuals stay ~1e-3–1e-2. Baselines (normalized frames): W01 r5 8.297e-3, W01 r12 1.874e-3, top1 Gc r16 5.613e-4, top1 Gc r25 4.222e-4, random r12 6.020e-2, random r16 3.484e-2. Frame AP best: W01 r5 1.197e-2, W01 r12 2.624e-3, top1 Gc r16 2.679e-3, top1 Gc r25 9.001e-4, random r12 2.947e-3, random r16 1.480e-3; i.e. did not beat baselines (only random frames improved, still far above PSD seeds).

**Conclusion:** the orthogonality set C3 is nonconvex and strongly incompatible with dense near-feasible PSD seeds: exact projection annihilates; soft top-1 projection removes only a small amount of the leakage and stalls in a shallow floor (best ~1e-5 here), then moves away; rank truncation/low-rank frames are too restrictive. No feasibility basin was reached; the numerical floor remains ~1e-5–1e-6, consistent with prior PGD results (best prior 2.5093e-6 at r=36).

## Bug note (honesty)

During final re-verification, `apdr_lib.fast_cross` was found to omit the transpose in the complex trace identity `Tr(beta_i^2 beta_j^2) = vec(beta_i^2)·vec((beta_j^2)^T)`. This only affects complex matrices with non-negligible imaginary parts (low-rank W05/W08 and frame inputs); corrected-Gc and lead seeds are real so their histories are unaffected. After fixing it, low-rank and frame experiments were rerun (`scripts/run_fix_final.py`, `outputs/logs/run_fix_final.log`), all final arrays were re-verified with shared `c7sq.verify_ensemble` (`outputs/verified_final_arrays.json`), and malformed prototype probe arrays (argument-order bug) were removed; probe JSON/logs are retained as diagnostics.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gen_gc_seeds.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_final.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_fix_final.py
```

All runs CPU-only, numpy/scipy only, no writes outside this agent directory, no git, no installs. Every saved array is labelled a numerical near-candidate; exact lift to Q(zeta7) was not attempted because no candidate is near the 1e-12 threshold.
