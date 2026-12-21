# R2-6 — lq-p4l-w07 round-2 high-rank / GNS report

Agent: `lq-p4l-w07` (Pod 4 lower). Task R2-6, tree `tree-cf3b9aaf4be9b9c1`.
**Status: numerical, no m=11 witness; no `povm_code` manifest; all residuals > 1e-12.**
All writes are under `runs/round2/pod4_lower_round2/agents/lq-p4l-w07/`.
Round-1 inputs read-only; CPU only; exact Python
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Wrap-up execution note

The lead's ROUND-2 WRAP-UP / stop-new-searches directive arrived while the
round-2 scripts were being prepared.  The only round-2 computation launched to
completion was the **GNS r=16 reconstruction/audit** (`scripts/gns_r16.py`),
which finished before the directive.  Factor-rank continuation/extension
(s=2..6 at r=9..12), K>1 block-frame searches, and GNS-seeded optimization were
**not launched** after the stop directive.  Their runnable utilities and
converters are present in `scripts/r2_utils.py`; round-1 best residuals are
recorded as inherited baselines in `outputs/summary_r2.json`.

## Headline results

1. **Correct GNS r=16 reconstruction (new round-2).**
   Built from the old SCS p=0.0005 pseudo-moment baseline
   (`upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json`) with
   `E` = top-16 eigenvector truncation of `M2` and `L0` the site-(0,0)
   localizing matrix.  The **correct site-dependent conjugation** is
   `G_a = diag(1/sqrt(lam)) E[newidx]^T L0 E[newidx] diag(1/sqrt(lam))`
   (equivalently the inverse permutation; both give the same residual).
   After scaling `rho = H0/Tr(H0)` and `beta_i^u = G_i^u/Tr(H0)`:

   | quantity | value |
   |---|---:|
   | max confusable cross-product Frobenius | **3.263580081073688e-5** |
   | sum residual (all messages) | 2.3245e-16 |
   | min eigenvalue of all `G_a` (before scaling) | +1.1868885e-6 |
   | min eigenvalue of `H0` | +8.649366e-3 |
   | max `i` difference `H_i-H_0` | 2.78e-17 |
   | hermiticity error | 6.29e-18 |

   This is a **PSD near-candidate / checked non-certificate only** (residual
   ~3.26e-5, six orders of magnitude above 1e-12); it is not a code.
   Arrays: `outputs/gns_r16.npz` (`G = G_direct`, plus `G_inv` and
   `G_w08_base`); numbers: `outputs/gns_r16.json`.

2. **Audit of the round-1 Upper-W08 GNS formula (bug confirmed).**
   W08's formula `E[newidx].T @ (L0 E)[newidx]` applies the same
   permutation `P` to both factors: `(P E)^* (P L0 E) = E^* L0 E`, hence is
   **independent of the target site/message**.  Numerically the variation
   over tested sites is `1.84e-18`.  So the round-1 "GNS operators" are a
   constant `r×r` matrix repeated at every site (a scaled localizing
   operator), not a genuine site-dependent GNS multiplication tuple.  The
   lead's independent reconstruction agrees: correct conjugation normalized
   residual `3.26358e-5` vs upper-formula `2.29078e-5` (both PSD
   near-ensembles); neither is <1e-12.  Do not use the upper-formula number as
   a GNS-tuple residual; record it only as a checked artifact/non-certificate.

3. **Inherited high-rank baselines (round-1 W07, read-only inputs; no round-2
   improvement runs launched).**

   Frame-exact rank-one-per-site K=1, m=11, best `Fo = 2 Σ_{i<j} ||M∘(W_iW_j^*)||_F²`:

   | r | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | Fo | 0.123771 | 0.110262 | 0.106244 | 0.101645 | 0.097952 | 0.092801 | 0.084078 | 0.085573 |

   General PSD beta, factor rank s=2 per site, m=11:

   | r | best F | max cross-product Fro | residual metric |
   |---:|---:|---:|---:|
   | 9 | 0.01192928462 | 4.948418967e-4 | 4.948418967e-4 |
   | 10 | 0.01286517187 | 3.492440847e-4 | 3.492440847e-4 |
   | 11 | 0.01364188462 | 4.051045967e-4 | 4.051045967e-4 |
   | 12 | 0.01458372033 | 2.861588040e-4 | 2.861588040e-4 |

   All far above 1e-12.  W11 block-frame arrays exist only for r=3..8
   (none for r=9..16), so no W11 r=9..16 array was available to warm start.

4. **Method status table.**

   | method | ranks | round-2 status | best residual / Fo |
   |---|---|---|---|
   | frame-exact K=1 | 9..16 | inherited from round 1; no new run | Fo 0.0841–0.1238 |
   | factor-rank s=2 PSD | 9..12 | inherited from round 1; continuation not launched | cross 2.86e-4–4.95e-4 |
   | factor-rank s=3..6 PSD | 9..12 | **not run** (wrap-up directive); utilities ready | — |
   | block-frame K>1 (K=2..r) | 9..16 | **not run** (wrap-up directive); utilities ready | — |
   | GNS r=16 correct conjugation | 16 | completed | 3.26358e-5 (PSD near-ensemble, non-certificate) |
   | GNS r=16 upper W08 formula | 16 | audited: constant operator, site variation 1.84e-18 | 2.29078e-5 per lead (artifact, not tuple) |

## Scripts and outputs

Runnable scripts (all in `scripts/`, deterministic, CPU-only):
- `gns_r16.py` — regenerates baseline `M2`, `L0`, top-16 truncation, correct
  `G_direct`/`G_inv` ensembles and W08-invariance audit; writes
  `outputs/gns_r16.json`, `outputs/gns_r16.npz` (ran exit 0 under mandated env,
  wall 79 s, user 5.3 s).
- `r2_utils.py` — round-2 factor/block-frame utilities:
  `load_factor`, `residual_metrics`, `pad_factor` (s=2→s=3..6), `save_factor_best`,
  `factor_to_blockframe` (K≥s with polar retraction), `blockframe_residual_metrics`,
  `save_block_best`; imports copied round-1 `graphutil.py` and
  `round1_psd_psd_search.py` (read-only copies under scripts/).
- `summarize_r2.py` — writes `outputs/summary_r2.json` from existing round-1
  baselines + round-2 GNS outputs (no search).
- `graphutil.py`, `round1_psd_psd_search.py` — copied round-1 utilities
  (confusability mask, classical m=10 frames, analytic-gradient factor
  PSD Adam, residual report) for round-2 reuse.

Outputs:
- `outputs/summary_r2.json` — machine-readable per-(r, method) summary.
- `outputs/gns_r16.json`, `outputs/gns_r16.npz` — GNS r=16 reconstruction and
  W08 invariance audit; arrays have `G`, `G_direct`, `G_inv`, `G_w08_base`
  (complex128, shape (11,49,16,16) for Gs and (16,16) for base).
- `outputs/SUMMARY.md` — short human-readable summary (same content as above).

No `.npz` here is a `povm_code` candidate; no certificate manifest was written
because no ensemble reached `<1e-12`.

## Reproduction

```bash
cd runs/round2/pod4_lower_round2/agents/lq-p4l-w07
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gns_r16.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/summarize_r2.py
```

(Next round, if compute available: `r2_utils.pad_factor` + copied
`ps.adam_psd` gives s=3/4/6 warm-started continuation from round-1 s=2 arrays;
`r2_utils.factor_to_blockframe` + a block-frame Adam over `MK=kron(M,ones(K,K))`
covers K=2..r; GNS r=16 seed is `outputs/gns_r16.npz["G"]`.)

## Falsifier / closed-bucket statement

- **Falsifier for this negative report:** any explicit m=11 ensemble in
  r=9..16 whose independent verifier residuals (sum, cross-product Frobenius,
  Hermiticity, PSD) are all `<1e-12`, or a saved GNS/factor array whose
  recomputed residual differs from the reported values.  None exists here;
  GNS correct residual 3.26358e-5, factor s=2 best 2.86e-4–4.95e-4, frame K=1
  best Fo 0.0841–0.1238.
- Work is only the Pod-4 lower-bound quantum decision `alpha*(C7⊠²) ∈ {10,11}`.
  It proposes/revives no classical upper-bound engine and none of Buckets 1–37,
  `POD1C`, `T4-SHEARER-TC-1118`, or `P3^d` local-field variance floors.  No
  protected paths, round-1 artifacts, common files, other pods, or Upper-half
  outputs were modified (read-only inputs only).
