# R2-6 / W10 — SDP/GNS-guided Round-2 search on C7⊠² (m=11, r=3..16)

**Agent:** `lq-p4l-w10` (reactivated seat; no spawn) · **Lead:** `lq-pod4-lower`
**Tree/task:** `tree-cf3b9aaf4be9b9c1` / `task-33` (R2-6) · **Pod:** `pod4_lower`
**Write scope:** only `runs/round2/pod4_lower_round2/agents/lq-p4l-w10/`.
All Python: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 0. Headline (round-2 wrap-up)

1. **Reproduced the upper-W08 GNS / multiplication-operator extraction** from the
   round-1 degree-3 m=11 SCS pseudo-moment (`p=0.0005`) for truncation ranks
   `r=d²`, `d=2..6`, normalized to `Tr rho=1`, and verified each with the shared
   round-2 `common.verify_ensemble`:

   | d | r | raw Tr H0 | min eig β (normalized) | sum residual | cross_product_fro_max | residual_metric |
   |---:|---:|---:|---:|---:|---:|---:|
   | 2 | 4 | 0.103637 | +1.37e−3 | 4.4e−16 | 1.298e−4 | 1.298e−4 |
   | 3 | 9 | 0.263656 | +1.07e−5 | 1.8e−16 | 5.118e−5 | 5.118e−5 |
   | 4 | 16 | 0.462238 | +3.53e−6 | 1.1e−16 | **2.291e−5** | **2.291e−5** |
   | 5 | 25 | 0.722341 | negative (~−2.8e−6) | 1.2e−16 | 1.673e−5 | not PSD |
   | 6 | 36 | 1.012491 | negative (~−2.0e−6) | 8.3e−17 | 8.603e−6 | not PSD |

   The best **PSD** GNS near-candidate is **r=16** with normalized
   `cross_product_fro_max = 2.291e−5` (all `β_i^u` PSD, message sums equal rho
   to `1.1e−16`). This is six orders of magnitude above the `<1e−12` manifest
   threshold. Arrays saved (near-candidate/control only, **not** manifests):
   `outputs/arrays/gns_r4_raw.npz`, `gns_r9_raw.npz`, `gns_r16_raw.npz`
   (keys `rho`, `betas`).

2. **Complete general-PSD block-frame (K=r) polish implemented** and warm-started
   from the r=16 GNS near-candidate:
   rows `(u,k)` with `Nk=49r`; `W_i=Q_i diag(lam)`, `Q_i^*Q_i=I_r`,
   `rho=diag(lam²)`, `MK=M⊗1_{r×r}`. This is complete for general PSD `β` at
   rank `r`. Exact fast identities used (derived in `r2_02_blockframe_polish.py`):
   with `A_i^u = W_i[u-block]` (r×r), `β_i^u = (A_i^u)^H A_i^u`,
   `S_i^u = Σ_{v≃u} β_i^v`, `S_tot^u = Σ_j S_j^u`,
   `Fo = Σ_{i,u} tr(β_i^u (S_tot^u−S_i^u))`,
   `∇_{A_i^u} Fo = 2 A_i^u (S_tot^u−S_i^u)`.
   Adam/Stiefel run (250 steps, lr 0.01, 123.5 s):
   `Fo: 2.34704 → 0.71122` (best), `Q` Stiefel error `3.55e−15`,
   `sum_residual 7.2e−16`, `min_eig_beta −8.1e−17` (PSD within solver floor),
   but **`cross_product_fro_max = 8.08e−2`** — the surrogate `Fo` (trace-product
   energy) dropped while the validation Frobenius product residual **worsened**
   relative to raw GNS `2.291e−5`. Six of 16 `lam` components collapsed to ~0
   (effective rank moves toward 10). Honest conclusion: the trace-product
   surrogate is not aligned with the Frobenius cross-product residual; raw GNS
   r=16 remains the best round-2 near-candidate. Output:
   `outputs/polish/r16_gns_warm_lr01_s250.json`,
   `outputs/arrays/polished_r16_gns_warm_lr01_s250.npz` (control only).

3. **SDP / spectral context (from round 1, unchanged).** Round-1 results used
   here as input: `θ(C7⊠²)=θ′=11.0069156990...`; CLARABEL full θ SDP status
   `optimal` (value `11.0069157246978`, min eig X `−9.66e−11`), closed form
   `11.0069156990181`; θ′ CLARABEL `11.0069157012986`; `m≤11` from the HS-Gram
   relaxation and `m=12` infeasible (lead/W03), twirled Shor trivial. The
   degree-3 pseudo-moment (`p=0.0005`, SCS) that seeds the GNS extraction is a
   near-feasible pseudo-moment, not a certificate and not a code. **No new
   CLARABEL SDP solve was completed in the round-2 wrap-up window** and no SCS-only
   claim is made; all round-2 numbers above are deterministic numerical outputs
   of `r2_01`/`r2_02`.

4. **No `povm_code` manifest:** no m=11 ensemble reached `<1e−12`. The arrays
   above are explicitly near-candidate/control only. Best residual by rank in
   round 2: r=4 `1.298e−4`; r=9 `5.118e−5`; r=16 `2.291e−5` (raw GNS, PSD).

## 1. Scripts / reproduction

```bash
cd runs/round2/pod4_lower_round2/agents/lq-p4l-w10
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/r2_01_gns_extract.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/r2_02_blockframe_polish.py \
  --rank 16 --warm gns16 --steps 250 --lr 0.01 --log-every 50 \
  --tag r16_gns_warm_lr01_s250 --save-arrays
```
Both exit 0 under the mandated environment (`r2_01` ~87 s, `r2_02` ~124 s CPU).
`r2_01` reads only round-1 read-only sources: upper-W08
`outputs/baseline_m11_x_p0.0005.json` and the old-campaign
`2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py` helper; it imports the
round-2 shared `common/c7sq.py` for `verify_ensemble`, `hash_array`.

## 2. Files

- `scripts/r2_01_gns_extract.py`, `scripts/r2_02_blockframe_polish.py`
- `outputs/gns_extract.json`, `outputs/gns_extract.log`
- `outputs/polish/r16_gns_warm_lr01_s250.json`, `outputs/polish_r16_gns_s250.log`
- `outputs/arrays/gns_r4_raw.npz`, `gns_r9_raw.npz`, `gns_r16_raw.npz`,
  `polished_r16_gns_warm_lr01_s250.npz` (arrays; no manifests)
- `README.md`, `submission.json`, `outputs/ROUND2_SUMMARY.md`

## 3. Status / falsifier / closed-bucket avoidance

- **Status:** numerical; no m=11 code, no α*=10 proof, no new dual certificate.
- **Falsifier:** an r∈[3,16] general PSD β ensemble with
  `common.verify_ensemble` residual `<1e−12` would be a valid candidate code
  (must be saved via `common.save_candidate` and a `povm_code` manifest prepared);
  failure of the round-2 local optimizer to reach `<1e−12` is negative numerical
  evidence only, not an exclusion. The trace-product surrogate result is
  falsified as a proxy for Frobenius residual by the r=16 run above.
- **Closed-bucket avoidance:** only the allowed Pod-4 finite-graph quantum
  decision `α*(C7⊠²)∈{10,11}`; no closed classical upper-bound bucket 1–37,
  no protected path, no other pod's round-2 output read/modified; round-1 files
  read-only; no git.
