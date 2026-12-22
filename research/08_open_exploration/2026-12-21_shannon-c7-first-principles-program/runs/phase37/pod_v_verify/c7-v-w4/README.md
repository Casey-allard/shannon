# c7-v-w4 — Phase-37 audit: valid n9 mixture theory/row law; only 2/66 pairs, interiors above endpoints; no drop/≤0 in valid completed scans; w1 mixture_n9 INVALID gross endpoints; full simplex/SLSQP incomplete; Pod S same-K coset tests no improvement

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-181`
Window 2026-12-21 20:14–20:18 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`E37-01..02`, `S37-01..02`, `ALL37-01`) |
| [submission.md](submission.md) | full phase-37 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase37; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present honest partial; Pod S root absent; Pod S w5 early pass=false pending w1/w2/w4 outputs.

**Mixture theory valid:** p=Σλ_j p_j∈P9 face, `Wp_j=θ^{−9}1` ⇒ `m=p^TWp=θ^{−9}` constant, `p_i^TWp_j=θ^{−9}`, `Z0=Nθ^{−9}=2.415977352616`; row law `μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0` probability; mixture row `K_x=Σλ_k μ_{k,x}`; **H−L concave≥`.882103906111`**; K1+K2 rank5/intersection dim4 size2401. **No general R2/Rφ convexity/vertex-optimality theorem.**

**Valid completed scans negative:** w2 12 crystals, **only2/66 pairs**; n9best–n9Rφmin cosets97,cweight `.0204081632653`: t0 `.006290758767103721/.5164315747890069`; t.1 `.304424063/.774439267`; t.2 `.549098964/.960168879`; t.5 **`.939978156/1.256519526`**; t.9 `.5774697666/.7930717970`; t1 `.26145148765148307/.42968279114913344`; interiors above endpoints, bestR2 t0,bestRφ t1. n9best–greedy_1 endpoints `.424640/.680415`; t.1 `.303102/.776831`,t.5 `.988372/1.299495`,t.9 `.688088/1.002556`; interiors above, best both t0. `any_pair_R2_le0=false`, `any_pair_Rphi_le0=false`, `any_below_n9_R2=false`, `any_below_n9_Rphi=false`. w4 endpoints4 only, no mixture evaluator/minima claims.

**w1 `mixture_n9.json` INVALID:** endpoints t0 `R_J=−23.032311598,R2=8.294240259,Rφ=11.523184591,H−L=12.366911572`; t1 `R_J=−24.70759629,R2=14.010305687,Rφ=15.057850418,H−L=17.091558276` vs true baseline `−.02082257/.006290758767/.516431574789/.882103906111`; gross normalization bug; **w5 does not accept w1, root doesn't cite; ignore.** w5 PTC PASS audits valid w2 pairwise grid/w3 theory/w4 partial. Full simplex/SLSQP/projected optimization NOT completed; no proof.

**Pod S:** w4 `single_coset_scan` 3078 tested, lowerR2=0, lowerphi=0; bestR2 `.006311023177593356` at support[0,154],weights[.99999,1e−5] > baseline; bestRφ `.5164870967700572` at [0,193],weights[.99999,1e−5] > baseline. w2 cosets_search 343 pair midpoints best at vertex baseline `.006290758767102167/.5164315747914952`; no improvement. w1 mixture_curves/w2 final/w4 random outputs pending; w5 early pass=false; Pod S root absent. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
