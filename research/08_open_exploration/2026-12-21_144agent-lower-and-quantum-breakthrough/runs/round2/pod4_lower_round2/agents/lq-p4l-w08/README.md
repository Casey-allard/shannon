# R2 W08 — basin/saddle diagnostics + perturbation polish of near-candidates (R2-6)

**Agent:** `lq-p4l-w08` (Pod 4 Lower, Round 2; existing seat, no new spawn)
**Tree:** `tree-cf3b9aaf4be9b9c1`; **Task:** R2-6 (task-33)
**Write scope:** only under `runs/round2/pod4_lower_round2/agents/lq-p4l-w08/`.
**Status:** numerical polish only. **No candidate reached residual `< 1e-12`; no m=11 `povm_code` manifest was created.** All improved arrays are numerical non-certificates saved under `outputs/improved/` with manifests explicitly marked `witness: false`.

## 0. Headline

All seven assigned near-candidates were **driven to strictly smaller residuals** by constraint-preserving projected-gradient descent in PSD β-space. None was a stationary local minimum: the projected gradient norm at every starting point is nonzero, and descent reduced the authoritative `common/c7sq.verify_ensemble` residual metric by factors 1.3×–28×.

| candidate | baseline residual metric | polished residual metric | factor | polished sum_residual | min eig β | witness (<1e-12) |
|---|---:|---:|---:|---:|---:|---|
| W05 r=5 cplx | 4.86170e-05 | **3.72578e-05** | 1.30× | 1.1e-16 | +4.08e-03 | no |
| W02 PGD r=3 uniform | 7.13995e-04 | **8.05551e-05** | 8.86× | 1.7e-16 | +6.77e-03 | no |
| W07 s=2 r=9 | 3.70466e-04 | **1.58128e-05** | 23.4× | 5.6e-17 | +2.17e-03 | no |
| W07 s=2 r=10 | 3.63588e-04 | **1.49031e-05** | 24.4× | 4.2e-17 | +1.84e-03 | no |
| W07 s=2 r=11 | 3.33417e-04 | **1.19314e-05** | 27.9× | 2.8e-17 | +1.75e-03 | no |
| W07 s=2 r=12 | 2.34612e-04 | **1.05970e-05** | 22.1× | 5.6e-17 | +1.58e-03 | no |
| GNS r=16 (d=4, Gu formula) | 2.29078e-05 | **9.75506e-06** | 2.35× | 4.2e-17 | +9.70e-06 | no |

**Best residual overall:** `9.75505945623823e-06` at `gns_r16` (`outputs/improved/gns_r16.npz`), followed by W07 r=12 `1.05970e-05`. Both are ~4–7 orders of magnitude above the 1e-12 witness threshold.

**GNS formula note (requested by lead):** I reconstructed the rank-16 GNS candidate using the **upper-W08 `falsifier.py` formula Gu** (i.e. `G_a = P^{-1} V L_a V^† P^{-1}` exactly as in that script, no conjugation change). Normalized by `Tr H0 = 0.462238`, this gives residual metric **2.2907783e-05** (raw `4.895e-06`), matching the lead's `Gu` value. I did **not** use the alternative mathematically-correct conjugation `Gc` (lead value 3.26358e-05). The polished starting array is the Gu-normalized one.

## 1. What was done

### 1.1 Inventory and independent reproduction (`scripts/r2_01_inventory.py`, `outputs/inventory.json`)

Read-only Round-1 inputs were loaded and all residuals recomputed with the authoritative `runs/round2/pod4_lower_round2/common/c7sq.py::verify_ensemble` (not trusting prior JSONs):

- W05 `povm_5_cplx_best`: 4.86170e-05; W05 also has `povm_5_real_best` 5.12e-05, `povm_4_real_best` 6.45e-05, `povm_4_cplx_best` 6.82e-05, `povm_3_cplx_best` 9.62e-05, etc.
- W02 `pgd_r3_uniform_s0_final`: 7.13995e-04; `pgd_r3_free_s0_final`: 7.75233e-04. (Observation: W02's `ap_r3_uniform_ztop1_s0_final` is lower, 1.14492e-04, and could be added to a future polish pool; not part of this run's assigned targets.)
- W07 `best_psd_r{9,10,11,12}_s2`: after reconstructing `beta_i^u = rho^{1/2} A_i^u rho^{1/2}` with `A_i^u=Y_i^u Y_i^{u*}` and `rho=L L^*/Tr(L^*L)`, residuals are 3.70466e-04, 3.63588e-04, 3.33417e-04, 2.34612e-04 (sum residuals ~3e-16).
- GNS d=4 (r=16) reconstructed directly from `upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json` via the upper falsifier GNS block; normalized `rho=H0/TrH0`, `beta=Gs/TrH0`: residual 2.29078e-05, raw min eig G +1.632e-06. Also saved d=5 (r=25) and d=6 (r=36) reconstructions for completeness; their Gs have tiny negative eigenvalues (~-2e-6) and residual metrics 1.67e-5 / 8.60e-6 but are not valid PSD ensembles.
- Saved normalized starting arrays for all targets: `outputs/start/*.npz`, plus `outputs/inventory.json` with metrics and beta rank histograms.

### 1.2 Polish method (`scripts/r2_02_polish.py`, `outputs/polish_results.json`)

Worked directly in the PSD β-space, using the exact objective
```
F2(beta) = sum_{i<j} sum_{u~v} || beta_i^u beta_j^v ||_F^2
         = sum_{i<j} sum_{u~v} Tr( (beta_i^u)^2 (beta_j^v)^2 )
```
and its Hermitian gradient
```
G_i^u = sum_{j != i} sum_{v ~ u} 0.5 * { beta_i^u , (beta_j^v)^2 }   (anticommutator)
```
(Because beta Hermitian PSD, `||beta_i beta_j||_F^2 = Tr(beta_i^2 beta_j^2)`, so this gradient is exact and cheap via `S2 = M @ B2`.)

Steps:
1. **Constraint-preserving retraction** `project_feasible`: batched Hermitian PSD clipping (`eigh`, clip negative eigenvalues to 0), then exact linear equalisation of message sums (`beta_i^u += (rho - s_i)/49`, `rho = mean_i s_i`), trace normalised to 1. Iterated 8–12 inner projections per retraction; final projection 20 iterations + exact equalisation.
2. **Cross-product-descent**: at each step, normalised projected gradient step `beta <- project_feasible(beta - lr * G/||G||)`, with backtracking (up to 7 halvings; adaptive lr). Bounded rounds: 30 steps for r=3, 25 for r=5, 12 each for r=9..12, 6 for r=16; deterministic (no random restarts in the descent).
3. **Perturbation / saddle diagnostics** at each starting point (deterministic RNG seed 101..107): random Hermitian constraint-preserving direction `D` with zero per-message sum (`D = H - H.sum_u/49`, normalised), directional derivative `Re<G,D>` and finite-difference curvature `(F(b+εD)+F(b-εD)-2F(b))/ε²` after retraction (ε=1e-4).
4. **Final independent verification** of every polished array with `common/c7sq.verify_ensemble`, hashes stored in per-candidate manifests.

Scope honesty: the bounded wrap-up run implemented the constraint-preserving descent and random-direction saddle probe; basin-hopping/simulated-annealing multi-restart and subspace-rotation variants were not run before the lead's wrap-up directive (the random direction probe is the only perturbation experiment executed). The controlled descent is deterministic and reproducible.

### 1.3 Basin / saddle diagnostics

- **Not local minima (nonstationary):** `grad_norm_start` is nonzero for all 7 candidates (2.24e-3 for W02, 4.55e-4 for W05, 5.85e-4–8.32e-4 for W07 r9..12, 1.89e-4 for GNS r16). Every run accepted steps and strictly lowered `F2`, so all are non-stationary points with a descending direction on the feasible manifold (or at least on the sampled retracted curve).
- **Sampled curvature:** random-direction curvature estimate is **negative** for W05 (−0.350) and W07 r9..12 (−8.38, −7.53, −6.87, −6.32), i.e. negative-curvature (saddle-like) directions exist near these points; positive along the one sampled direction for W02 (+0.0228) and GNS r16 (+5.46e-4), but those still have nonzero gradient and descend substantially. Interpreted carefully: the sampled curvature is one random projected direction after finite-difference retraction, not a full Hessian spectrum; `curv<0` is evidence against a local minimum, `curv>0` is not evidence for one because the gradient is nonzero.
- **Descent improvements:** W02 dropped 8.86× (7.14e-4 → 8.06e-5), W07 dropped 22–28× (3.3–3.7e-4 → 1.06–1.58e-5), GNS r16 dropped 2.35× (2.29e-5 → 9.76e-6), W05 dropped 1.30× (4.86e-5 → 3.73e-5). The sharpest relative gains are the W07 s=2 r=9..12 family, suggesting those saved points were far from a stationary point of F2 (the W07 optimizer stopped after only 120 Adam steps).
- All polished solutions remain close to the initial data (constraint sums still satisfy `sum_residual` 3e-17–1.7e-16, min eig β positive 9.7e-6–6.8e-3, min eig rho positive 4.75e-4–0.33).

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-p4l-w08
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/r2_01_inventory.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/r2_02_polish.py
```
(`r2_01_inventory.py` takes ~120 s, mostly loading the 540×540 NPA moment data / GNS reconstruction; `r2_02_polish.py` takes ~30 s. Both exit 0 under the mandated environment and were run with `CUDA_VISIBLE_DEVICES=""`.)

Contents:
- `scripts/r2_01_inventory.py` — read-only inventory + GNS reconstruction (`outputs/inventory.json`, `outputs/start/*.npz`).
- `scripts/r2_02_polish.py` — bounded projected-gradient polish + diagnostics (`outputs/polish_results.json`, `outputs/improved/*`).
- `outputs/inventory.json` — baseline residuals for W05/W02/W07/GNS.
- `outputs/start/` — normalized starting arrays (`w05_r5_cplx`, `w02_r3_uniform`, `w07_r9..r12_s2`, `gns_r16`).
- `outputs/polish_results.json` — full diagnostics per candidate.
- `outputs/improved/{name}.npz` (`rho` complex128 r×r, `betas` complex128 11×49×r×r) and `{name}.manifest.json` (shape/dtype/sha256, baseline/polished residuals, `witness: false`; NOT official `povm_code` manifests because residual >1e-12).
- `outputs/SUMMARY.json` — compact table of baseline vs polished residuals + diagnostics.
- `logs/r2_01_inventory.log`, `logs/r2_02_polish.log` — captured stdout.

## 3. Claims ledger and falsifier

| Claim | Status | Evidence |
|---|---|---|
| Baseline residuals reproduced independently: W05 4.86170e-5, W02 7.13995e-4, W07 3.70/3.64/3.33/2.35e-4, GNS(Gu) 2.29078e-5 | exact float reproduction via `common.verify_ensemble` | `outputs/inventory.json`, log |
| All 7 candidates are non-stationary / can be driven to smaller residual | numerical | `outputs/polish_results.json`, improved arrays |
| Polished best residuals: GNS 9.755e-6; W07 r12 1.060e-5, r11 1.193e-5, r10 1.490e-5, r9 1.581e-5; W02 8.056e-5; W05 3.726e-5 | numerical, authoritative verify | `outputs/polish_results.json` |
| Any m=11 exact alpha* code (<1e-12) | **NOT found; none claimed** | all residual metrics ≥9.75e-6 |
| GNS formula used | upper-W08 Gu (no conjugation change); not Gc | `r2_01_inventory.py` GNS block; README §0 |

**Falsifier:** an explicit `(rho, betas)` with `common/c7sq.verify_ensemble` `residual_metric < 1e-12` (and PSD/hermiticity within 1e-9) would be a manifestable m=11 witness; no such array was produced. A smaller residual than the table would falsify "best residual" for this run, not the underlying open question.

## 4. Closed-bucket avoidance

No closed classical upper-bound bucket (Buckets 1–37) is retried or dressed; work stays in the finite-dimensional entanglement-assisted zero-error `alpha*(C7⊠C7)` POVM/β-ensemble problem with general PSD blocks. Only read-only Round-1 inputs and lead-provided common files were used; all Round-2 writes are under `runs/round2/pod4_lower_round2/agents/lq-p4l-w08/`. No git commands, no installs, no GPU.
