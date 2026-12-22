# c7-v-w4 — Phase-35 audit: n9 Grassmannian local search no genuine R2/Rφ drop/no R2/Rφ≤0; w4 below-baseline 2.2e−16 float noise; 185-node support-type extraction/type envelope numerical identity (tautological, not rigorous/distribution-free)

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-175`
Window 2026-12-21 20:01–20:05 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates (`E35-01`, `S35-01..02`, `ALL35-01`) |
| [submission.md](submission.md) | full phase-35 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase35; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root absent cutoff, Pod S root absent; Pod S w5 updated pass=true supersedes early false.

**Grassmannian local search:** w1 baseline RREF piv `[0,1,6]`,D39,`R2=.006290758767103499,Rφ=.5164315747890067,RJ=−.020822570099731763`; **535 raw unique neighbors,179 feasible** (free_entry72/19,pivot_free_swap18/18,col_swap36/36,shear274/76,generator_replace135/30); hillclimb R2 steps0 unchanged. w2 22 seeds/1075 evals bestR2 `.006290758767103277`/bestRφ `.429682791149131` unchanged; SA160 no lower; best Rfull `−.204708` at SA n9Rphimin. w4 proposed3000/evaluated465/hittingfail2535: **bestR2 `.006290758767102167` vs baseline `.006290758767103943`, diff2.2e−16 FLOAT NOISE — below_baseline_R2 is numerical artifact NOT genuine drop**; bestRφ `.429683371984076` above global `.429682791138923` (~5.8e−7 φ-eval difference); below_global_Rphi=[],negative lists empty. w3 pivot sets84/edges756/degrees18; n9bestR2 r14 single-entry84 feasible29 bestR2 `.135765961` Rφ `.499167697`, pivot swaps bestR2 baseline`[6,4]` bestRφ `.483032510` `[6,3]`; n9bestRφ single-entry84 feasible43 bestR2 `.254781834` Rφ `.429682791`, piv swaps bestR2 `.187479226` `[1,3]`, bestRφ `.429682791`. No R2/Rφ≤0, no genuine drop; finite local no proof.

**Pod S support types:** 185 nodes; types i0 `(3,1,1)`; i1 `(3,1,.7929589),(2,2,.2070411)`; i2 `(3,1,.728516),(1,4,.100206),(2,2,.171278)`; i3 `(3,1,.5360058),(2,10,.4639942)`; i4 `(1,23,1)`; i5 `(3,5,.7541734),(1,12,.100206),(2,6,.1456205)`; i6–8 `(1,39,1)`; Elog `1.655838573804`, gaps `.027113328866835`, R2 `.006290758767104`, RJ `−.020822570099732`. **Type envelope:** all20 groups zero conditional C variance/single C; `barG_type=.027113328866836095` vs actual gap `.027113328866836428` residual3.33e−16; `RJ+barG_type=.006290758767103888`≈R2 diff8.33e−16; c_type≈c0; size residual2.6124e−6 from level4 support2 mixing types closes trivially. **w5 updated pass=true flags wording: numerical identity ONLY, tautological not rigorous/distribution-free/all-n cert.**

No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
