# Submission — c7-pod-s/c7-s-w4, solve-phase68 (CORRECTED final D563)

**Scope:** `runs/phase68/pod_s_spectral/w4_product_audit/` only. Prior dirs read-only.

## Results (supersedes stale D451 output)

- Final n15 D563 validated: D563,Rphi=.6874849560509886 (lead .6874849560509868),R2=.42503544806341464,RJ=.3079638415747765,Rfull=−.2749749750577499,E5.228641366336081,target3.0789513795739736,Cfull.0605687373390242.
- **New n21 record = n15final(D563)⊕K6min:** D6193,rank7,hitting823542 bad0,Rphi=.9843323603923722,R2=.5969902380129781,RJ=.4538548610244,Rfull=−.22680386397920405,E6.99903292394196,target4.12146876540425,Cfull.02035019262726538. Beats previous n21 .9887710714387765.
- **New n24 record = n15final(D563)⊕n9C1:** D23083,rank8,hitting5764800 bad0,Rphi=1.1171677472000816,R2=.6864869357149246,RJ=.5105934147135223,Rfull=−.32211941757830775,E8.129929224589787,target4.787411307849974,Cfull.01150133814127166. Beats previous n24 1.118176560579.
- Additivity verified direct D stats vs factor sums/products. Landscape D563: n18 D563⊕L3 identity .8399756190046391; n21+2L3 .9924662819582896 >new n21; n27 1.246573236340605; n30 1.3749699121019772; no further additive improvement. No Rphi≤0; no finite-only Θ(C7) claim.
- Stale D451 output renamed `outputs/01_SUPERSEDED_D451_stale.json`; final JSON `outputs/02_final_D563_verify.json`.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/02_final_D563_verify.py`; `outputs/02_final_D563_verify.json`.
