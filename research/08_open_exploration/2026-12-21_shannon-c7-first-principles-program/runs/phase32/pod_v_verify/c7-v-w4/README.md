# c7-v-w4 — Phase-32 audit: L=ln3 G2 short .000944 at n9; valid support-conditioned barG local certifies n9/all13; conservative G3 closes n9; w2 invalid stratified/05; local float64 certs only, no uniform proof

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-166`
Window 2026-12-21 19:35–19:42 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E32-01..02`, `S32-01..03`, `ALL32-01`) |
| [submission.md](submission.md) | full phase-32 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase32; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present honest, Pod S root absent cutoff; Pod S w5 pass=true discrepancies.

**G2 with L=ln3 (C_i≥1/3) FAILS n9 baseline:** per-level EC `[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]`, μ `[.430449407,.201015804,.510114941,.200706920,0,.313551502,0,0,0]`, Var `[0,.004798711,.029922283,.001457489,0,.012613254,0,0,0]`, g `[0,.002319437,.017281464,.000726528,0,.006785900,0,0,0]`, G_L3 `[0,.001819287,.012555849,.000552130,0,.004951196,0,0,0]`; **ΣG=.019878462865946** vs gap `.027113328867`; RJ+ΣG `−.000944107234<0`, c_env `−.000104900804<0`. Per-level L_i=ln(max s_i)=ln3 no improvement. Root `.01987846/.02082257/.000944` reproduced.

**NEW VALID support-conditioned barG w3/w4:** `barG_i=μ_i+lnΣ_s mass_{i,s} exp(G(μ_s,v_s;ln s)−μ_s)≤g_i`. n9 `ΣbarG=.027110716433` (shortfall2.6124338e−6), **`RJ+ΣbarG=+.006288146333>0`** ⇒ certifies R2≥.006288146333>0 at n9 baseline (float64 local); residual only level4 support2 variance `8.572e−5`; w4 all13 tested crystals RJ+ΣbarG>0 min n9, `any_Gcond_gt_g=False`. **w2 G_stratified `.036474842>actual gap .027113` INVALID (missing class normalization, g_cond negative); w2 05 support_conditioned sumG_support `1.497` invalid; flagged/not used; root records w2 flag.**

**Conservative third-moment G3:** raw w2 G3 slightly exceeds actual gaps levels1&3 due dual tolerance; w5 dual-adjusted `G3_adj=[−7.27e−15,.002319426184883,.017264753809418,.000726511929851,0,.006774360450061,0,0,0]`, **sum `.02708505237420658`, RJ+ `.00626248227447615>0`, c_env3 `.00069583136383>0`**; valid lower bound certifies n9 baseline via first3 moments (float64 local). w4 `G_L3=.019878` is 2-moment not sharp G3, fails baseline `.000944`. w1 H_minusL field wrong `−4.9556`; ignore, moments/EC correct.

**All-crystal:** only n9best fails G2 by `.000944107`; other11+H crystals pass positive; Pod S 647 n6 G3 max shortfall `−.01618617`, 0 positive; no R2≤0/Rφ≤0 counterexample. Local per-crystal float64 certificates only; no interval/rational, no uniform distribution-free/all-n proof; actual R2 `.006290759` positive; R2/Rφ remain live. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
