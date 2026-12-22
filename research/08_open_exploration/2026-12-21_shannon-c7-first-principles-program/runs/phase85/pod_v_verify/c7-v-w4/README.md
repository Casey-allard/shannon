# c7-v-w4 — Phase-85 n15 audit: NO genuine strict lower Rφ than CURRENT D563 exact Decimal100 `.6874849560509863193913739811488734606957940985318197437128869930262447344346427346102620586955165849126563325…` at monitor04:53. Independent baseline full MITM+brute rank5,piv[0,1,2,5,9],hit16806bad0,D563,hist563,Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,R2 `.42503544806341464`,RJ `.3079638415747734`,Rfull `−.2749749750577508`; Decimal100 matches record. **CRITICAL REFUTATION — PodE w1 float-lower `col2 v294` candidate:** rank5 brute16806bad0,D563,hist identical; float Rφ `.6874849560509859` below by4.2e−16 but independent Decimal100 candidate = baseline +`2e−109` HIGHER/not lower → exact tie/rounding artifact NOT new record. w1 strictFalse; w2 n_improve0,n_tie20,n_worse8861; w5 any_new_bestFalse. S root complete-with-partial no lower; S w1 SA10040x2 baseline; S w2 exhaustive/676 identity; S w3 gauge ties D563, structural valid worse; S w4 SA1600/550 baseline. PodE w1 17763 proposals/17748 feasible; w2 8881 sign reps/17748 evals; w5 audit baseline/candidates; PodE root absent. **No new n15 lower → no propagation n30/n36; n30 current Rφ `1.3749699121019736`, n36 current Rφ `1.6343827662191206` unchanged; n45 unchanged.** n21/n24/n27/n33 unchanged. NO proof/Θ; corridor unchanged; α(C7⁴) authority108–112 Lean114, 108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase85 · **5 candidates** (`S85-01..04`, `ALL85-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates |
| [submission.md](submission.md) | full phase-85 n15 audit including Decimal refutation |
| `scripts/verify_decimal_candidate85.py` | independent high-precision Decimal100 comparator |
| `outputs/audit_phase85_n15_candidate_clean.json` | independent full MITM/brute baseline + float-lower candidate |
| `outputs/audit_phase85_candidate_decimal_clean.json`, `.out` | Decimal100 comparison baseline vs candidate |
| `outputs/audit_phase85_summary.json` | complete summary/monitor receipt |

## FINAL ANSWER
**Current n15 D563 holds; no genuine strict lower Rφ.** Float-lower candidate col2v294 is Decimal100 baseline+2e−109 (not lower) = tie/rounding artifact. No new n30/n36 propagation; no proof/Θ; corridor unchanged; α(C7⁴)=108 never upper. See `submission.md`.
