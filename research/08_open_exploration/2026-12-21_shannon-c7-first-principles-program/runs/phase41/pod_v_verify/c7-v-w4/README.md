# c7-v-w4 — Phase-41 audit: P6 matrix/rank/feasibility setup valid; full random-objective LP vertex sampling NOT completed — HiGHS attempt timed out with 0 vertices returned, no vertex R2/Rφ/optimality/support; n6 local coset scans no improvement; baseline pairing corrected; no drop/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-193`
Window 2026-12-21 20:40–20:44 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`E41-01..02`, `S41-01..02`, `ALL41-01`) |
| [submission.md](submission.md) | full phase-41 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase41; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root absent cutoff; Pod S root absent; Pod S w5 early pass=false pending.

**P6 setup valid:** `p∈R^117649`, `W^{⊗6}p=θ^{−6}1,p≥0`; W rank5 eigenvalues `[7.2e−17,2.57e−16,.7530203962825329,.753020396282533,1.6920214716300952,1.6920214716300959,2.1099162641747427]`; reduced **A=R^{⊗6} shape(15625,117649), nnz11,390,625, full row rank15625**, affine dim **102024**, BFS support≤15625; RHS `θ^{−6}=.0007498995261957689`; A rowsum `s^6=88.22492935740594`; `sum p=1` follows; uniform p residual `6.288372600415926e−18` sum1; known K*, orbit5_R2min, leadK support2401 residual `7.589415207398531e−19`. **K\*** R2 `.030747107974950838`,Rφ `.32819457847276823`,R_J `−.020398119959694316`,Rfull `.04817111107854677`,D11; **orbit5_R2min** K `[[0,1,0,1,2,3],[1,2,2,0,5,3]]` R2 `.02195543222542029`,Rφ `.3274220501949834`,R_J `−.011568915343363795`,Rfull `.04817111107854677`,D11,E `1.7703915576058784`,target `1.0425173858302763`,Cfull `.33598508935985066`; **leadK** R2 `.19025347302616802`,Rφ `.3288200505592862`,R_J `.10564876689941238`,Rfull `−.06534700081814582`; **n6 Rφ-min other orbit** R2 `.17195478994956304`,Rφ `.2968474043413578`,R_J `.14589101945006422`. Brief pairing `.030747/.296847` mixes K* R2 with different-orbit Rφ-min; K* Rφ `.328194578473`; n6 R2min orbit Rφ `.327422050195`; n6 Rφ min `.296847404341` other orbit.

**Full random-objective LP vertex sampling NOT completed; no vertex sampled/evaluated.** Pod S w2 one bounded HiGHS attempt `time_limit25s`: `status1,successfalse`, message `Time limit reached. (HiGHS Status 13: model_status is Time limit reached; primal_status is Infeasible)`, nit2284, wall27.77s; **0 vertices returned**; `no_new_vertex true`, `no_counterexample_found true`, `no_R2_below_n6_min true`, `no_Rphi_below_n6_min true`. **Primal Infeasible at timeout NOT P6 infeasibility (known crystals feasible).** Pod E w4 full LP NOT run: W tensor85,766,121 nnz (~.686GB CSR),117649 vars/constraints, no wall-time/memory; no vertices/R2/Rφ. Pod E w1/w2 scripts only no outputs; Pod S w1 LP script no output; Pod E w5 PASS2/2 limited setup/audit; Pod S w5 early pass=false. **No optimality status/vertex support/basis or vertex R2/Rφ/RJ/Rfull exists; no drop/counterexample/proof.**

**Pod S w4 local n6 coset/random q scans no improvement:** single_coset_scans orbit5_R2min tested336, bestR2/bestRφ baseline delta0; Rphimin_scan tested336; random_q orbit5 tested56 best baseline; no lower. `02_mix_diffK` script no output. No R2/Rφ≤0/drop below n6 minima; no proof. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
