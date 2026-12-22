# c7-v-w4 — Phase-42 audit: P4 LP vertices valid; new below-n9 Rφ .412254432700 independently reproduced (sample0, status0 optimal, support625, residual1.27e−14) but above n6 .296847/n3 H .152491; R2 .215188752169 above n9/n6/n3 H; P5 zero vertices; Pod S evaluator bug fixed; no R2/Rφ≤0/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-196`
Window 2026-12-21 20:47–20:52 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates (`E42-01..02`, `S42-01`, `ALL42-01`) |
| [submission.md](submission.md) | full phase-42 audit report |
| `scripts/audit_p4_vertex0.py` | independent reproduction of P4 Gaussian sample0 |
| `outputs/audit_p4_vertex0.out`, `outputs/p4_vertex0.npy` | independent receipt + saved vertex p |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase42; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root absent cutoff20:50:43; Pod S root absent.

**P4 LP valid:** A=R^{⊗4} shape625×2401,nnz50,625,rank625; b=θ^{−4}=`.008254080867570464`. **Pod E w4 6 Gaussian random-objective HiGHS vertices all success status0 Optimal, support625=rank, residual≤9.263e−14:** s0 **R2 `.21518875216934985`, Rφ `.41225443269979967`, R_J `.07239629392787861`**; s1 `.2222433063774507/.42342085975446486/.07196537452472129`; s2 `.21937475749837088/.428730858468126/.07111690253015146`; s3 `.21840881857325667/.41939242955623235/.07193887255126508`; s4 `.23735538289753677/.4392146686637799/.08459774498310857`; s5 `.21547074895681861/.41815638814856637/.06886342197939`. Best R2 and best Rφ both s0.

**Independent rerun `outputs/audit_p4_vertex0.out` reproduces s0 exactly:** success true,status0,residual `1.2660011927678738e−14`,min_p0,sum_p `1.0000000000000755`,support625,E `2.9517004243140574`,m `.008254080867570464`,target `1.7381460032894311`,E_neg `1.953334755458781`,E_phi `2.150400435989231`,R2 `.21518875216934985`,Rφ `.41225443269979967`,R_J `.07239629392787861`; p saved `outputs/p4_vertex0.npy`. **New Rφ `.412254432700` BELOW prior n9 tested minimum `.429682791149` by `.017428358449`, but ABOVE n6 Rφ min `.296847404341` and n3 H `.152490662954`; positive. R2 `.215188752169` ABOVE n9 `.006290758767`, n6 `.021955432225`, n3 H `.081251211`; no R2 drop; no R2/Rφ≤0.**

Other P4 random vertices higher: Pod E w1 30/30 successes support623–625,minR2 `.9062110349778972`,minRφ `1.119468084007547`; Pod S w2 24 P4 attempts success support625 R2 `.917–1.042`,Rφ `1.13–1.225`; known line `.7848506218736011/.892423554034596`. **P5 no LP vertex:** shape3125×16807,nnz759,375,rank3125; Pod E w4 two status1 timeouts (~26.2/51.9s) no x/fun; Pod S w2 one status1 timeout28.11s, no saved; zero P5 vertices/R2/Rφ; timeout not infeasibility. **Pod S w1 P4 initial evaluator bug divide-by-zero log fixed w2:** saved vertex0 `.9480951143260659/1.160974094287416`, vertex1 `.9043275735853992/1.1181615383022687`,support625; known line L1230 `.7848506218736011/.892423554034596`. **w5 Pod S updated pass=true limited, discrepancies explicit** (w4 no output; P5 no vertex; P4 two saved vertices only; no full matrix rebuild/recompute from saved p). No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
