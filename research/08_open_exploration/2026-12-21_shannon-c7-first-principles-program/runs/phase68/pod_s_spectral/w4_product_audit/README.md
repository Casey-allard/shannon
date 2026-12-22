# Phase 68 / W4 — CORRECTED final D563 n21/n24 products (new records)

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase68, tree-6be26c8968d658d3)
**Write scope:** `runs/phase68/pod_s_spectral/w4_product_audit/` only.

## 0. URGENT correction / bottom line

- Earlier `outputs/01_n21_n24_verify.json` used a **stale intermediate n15 D451**
  and is **superseded**; it is retained renamed
  `outputs/01_SUPERSEDED_D451_stale.json` for history only, **not current**.
- Rerun with **final verified n15 D563** K15 rows from PodV
  `pode_n15_candidate_687484956051_ordered.json`:
  `[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]`.
- **Both final D563 products ARE new n21/n24 records:**
  - **n21 = n15final(D563) ⊕ K6min**: D=563×11=**6193**, rank7, hitting
    all823,542 nonzero bad0; **Rphi `.9843323603923722`** (additive predicted
    `.9843323603923466`), R2 `.5969902380129781`, RJ `.4538548610244`,
    Rfull `−.22680386397920405`, Ea=6.99903292394196,
    target=4.12146876540425,Cfull=.02035019262726538.
    Beats previous n21 record `.9887710714387765` by `.0044387110464`.
  - **n24 = n15final(D563) ⊕ n9C1**: D=563×41=**23083**, rank8, hitting
    all5,764,800 nonzero bad0; **Rphi `1.1171677472000816`** (additive
    predicted `.1.1171677472001182`), R2 `.6864869357149246`,
    RJ `.5105934147135223`, Rfull `−.32211941757830775`,
    Ea=8.129929224589787,target=4.787411307849974,
    Cfull=.01150133814127166.
    Beats previous n24 record `1.118176560579` by `.0010088133789`.
- Final factor validations:
  - n15final D563: Rphi `.6874849560509886` (lead `.6874849560509868`),
    R2 `.42503544806341464`, RJ `.3079638415747765`,
    Rfull `−.2749749750577499`, Ea5.228641366336081,
    target3.0789513795739736,Cfull.0605687373390242,Z4.349988393135243.
  - K6min D11: Rphi `.29684740434135803`, R2 `.17195478994956304`,
    Z1.8005087623960394,Cfull.33598508935985066.
  - n9C1 D41: Rphi `.42968279114912966`, R2 `.26145148765148174`,
    Z2.4159773526158603,Cfull.18988901942754208.
- Additivity verified direct D stats vs factor sums/products to ~1e−11–1e−14;
  full K21/K24 matrices in `outputs/02_final_D563_verify.json`.
- No Rphi≤0; new records still above n12/n9; no finite-only Θ(C7) claim.

## 1. Additive landscape with final D563

- n18 D563⊕L3 identity `.6874849560509886+.1524906629536505 =
  .8399756190046391` (not yet order-optimized here; previous n18 D451 ordered
  record `.8524971950493065` is superseded by this lower factor baseline,
  expected further order improvements possible).
- n21 D563⊕2L3 `.6874849560509886+.304981325907301 =
  .9924662819582896` > new n21 record `.9843323603923722`.
- n21 D563⊕K6min **`.9843323603923722` new record**;
- n24 D563⊕n9C1 **`.1.1171677472000816` new record**;
- n27 D563⊕n12new `.6874849560509886+.5590882802896164 =
  1.246573236340605`;
- n30 D563² `1.3749699121019772`.
- Factor alternatives: all8 L3 lines equal `.1524906629536505`; n6min
  `.296847404341358` smallest; n9C1 `.429682791149130` smallest; n12new
  `.559088280289616` smallest; n15final D563 `.687484956050987` smallest.
  No further additive combination improves these new records.

## 2. Files / timings

- Final run wall7.24s (D21 stats .11s, D24 stats .48s; hitting K24 5.76M
  coefficients verified bad0).
- [scripts/02_final_D563_verify.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase68/pod_s_spectral/w4_product_audit/scripts/02_final_D563_verify.py>)
- [outputs/02_final_D563_verify.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase68/pod_s_spectral/w4_product_audit/outputs/02_final_D563_verify.json>)
- [outputs/01_SUPERSEDED_D451_stale.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase68/pod_s_spectral/w4_product_audit/outputs/01_SUPERSEDED_D451_stale.json>)
  (stale, do not cite as current)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase68/pod_s_spectral/w4_product_audit/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase68/pod_s_spectral/w4_product_audit/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
