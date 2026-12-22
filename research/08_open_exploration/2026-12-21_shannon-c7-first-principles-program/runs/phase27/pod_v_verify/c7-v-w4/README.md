# c7-v-w4 — Phase-27 audit: lead n6 crystal verified (Rfull<0, H−L .588069); second K* refutes R_J positivity on P6 (RJ −.020398, R2/Rφ positive); scan647; n9 limited

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-151`
Window 2026-12-21 18:57–19:01 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 7 candidates (`E27-01..04`, `S27-01..02`, `ALL27-01`) |
| [submission.md](submission.md) | full phase-27 audit report |
| `scripts/audit_n6_hitting.py`, `scripts/audit_n6_hitting_second.py` | independent enumeration/membership/evaluator for both K crystals |
| `outputs/audit_n6_hitting.out`, `outputs/audit_n6_hitting_second.out` | independent receipts |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase27; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff.

**Lead n6 crystal K verified exact:** `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`, K size49 all nonzero hit `{3,4}`, K∩D6={0}, K⊥2401; p uniform K⊥∈P6 global u1 minimizer `W^{⊗6}p=θ^{−6}1` residual≤7.59e−19; my independent `audit_n6_hitting.out`: E[a] `2.012287188989`, target `1.184960677649`, Cfull `.326405868418`, **Rfull `−.065347000818<0`**, RJ `.105648766899`, R2 `.190253473026`, Rφ `.328820050559`, **H−L=ln2401−6lnθ=.588069270741** (lead brief `4.47989` WRONG corrected). **Second K\* verified:** `v1=(4,2,1,4,3,0)`, `v2=(4,3,1,1,0,2)`, all48 nonzero hit `{3,4}`, K⊥2401, p uniform K⊥∈P6 global u1 minimizer; my independent `audit_n6_hitting_second.out`: Ea `1.770391557606`, target `1.042517385830`, Cfull `.335985089360`, Rfull `.048171111079`, EC `[.7346970641,.7376848874,.6928428331,.9582643319,1,1]`, **RJ `−.020398119960<0`**, R2 `+.030747107975`, Rφ `.328194578473`, H−L `+.588069270741`. **R_J positivity REFUTED on P6 face; R2/Rφ positive; kills only R_J/R_full relaxation positivity, NOT H−L/TRMI/Θ.**

**Scan:** Pod E w2 647 hitting planes: 96 Rfull<0 (min lead `−.065347`), min RJ `−.020398` K*, min R2 `+.02195543223`, min Rφ `+.29684740434`, any_R2_le0 false/any_Rphi_le0 false; Pod S w2 7 GL2 orbits agree n_Rfull_negative1; n9 limited K6+K3 Rfull `.0159042`/RJ `.1869`/R2 `.2715`/Rφ `.4813`; three_lines `.2437536` all positive; full3D sweep incomplete. Pod E root honest; Pod S root absent cutoff; Pod S w5 pass true discrepancy H−L typo; w1 earlier wrong EC/RJ/R2/Rφ fixed; no Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
