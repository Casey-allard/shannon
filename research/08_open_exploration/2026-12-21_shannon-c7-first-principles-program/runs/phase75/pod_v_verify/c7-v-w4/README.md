# c7-v-w4 — Phase-75 audit: independently verified proposed **n24 = FINAL n21 D7633 `.9606797317418048`⊕line(1,2,3)** gives **NEW n24 Rφ RECORD `1.1131703946954694`**, D22899, rank8, pivots[0,1,2,3,4,5,13,21], **direct brute ALL5764800 nonzero bad0**, full MITM **D=22899**, Z10.509473441956604, Ea8.303733947128453, target4.8897584096577775, Cfull.011368986302899892, R2 `.7010905112052201` positive, RJ `.5174854656283534`, Rfull `−.412892279045729`. Additivity matches final n21+line sums within1.4e−14 (RJ float1.3e−12). Beats old n24 D22759 `1.1169961080013882` by `.0038257133059187` (~.3425%). **NOT Pareto all:** improves Rφ lower, Rfull MORE negative by `.094928842889` (improves), Cfull lower by `.00008258965` (improves); **regresses R2 upward/WORSE `+.0081273647506832`** (new `.7010905` > old `.6929631`, positive), **RJ upward/WORSE `+.000044220106709`** (new `.5174855` > old `.5174412`; lower better), Ea/target upward/WORSE, D grows +140 (22759→22899); old Rfull −.317963 was less negative/worse. Still POSITIVE not≤0, above n9 `.429682791149` by `.683487603546`; not global. Alternatives all8 lines same; n27/n30/n33/n36/n42 variants worse/no new records; w5 pass=True confirms Z actual10.509473441956604 not lead guess~9.873. Only final n21 D7633 factor used; stale ordered D7317/PodS .9644766/PodE .960993 flagged. NO proof/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase75 · **3 candidates** (`S75-01`, `S75-02`, `ALL75-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 3 candidates |
| [submission.md](submission.md) | full phase-75 audit/new n24 record report |
| `scripts/verify_n24_D22899.py` (inline receipt), `outputs/audit_phase75_n24_D22899_clean.json`, `.out` | independent full MITM+direct brute construction of n24 D22899, metrics/hist/EC/additivity/comparisons |
| `outputs/audit_phase75_summary.json` | complete summary/receipt |

## FINAL ANSWER
**New verified n24 Rφ record `1.1131703946954694` D22899 rank8.** Beats old n24 `1.1169961080013882` by `.0038257133059187`. NOT Pareto: improves Rφ/Rfull(more negative)/Cfull(lower); R2 and RJ regress upward (worse), Ea/target worse, D grows+140. Positive not≤0 above n9 by `.683487603546`; not global. No proof/Θ; corridor unchanged; α(C7⁴)=108 never upper.
- **S75-01 VALID:** K24=block diag final n21 D7633 K+line; rank8,piv[0,1,2,3,4,5,13,21],hit5764800bad0,D22899,Z10.509473441956604,Ea8.303733947128453,target4.8897584096577775,Cfull.011368986302899892,R2 `.7010905112052201`,RJ `.5174854656283534`,Rφ `1.1131703946954694`,Rfull `−.412892279045729`; additivity matches; S w1/w2/w4/w5 agree.
- **S75-02 VALID tradeoff/audit:** old n24 R2 `.6929631464545369`,RJ `.5174412455216446`,Rfull `−.3179634361563961`; new R2 higher +`.00812736` worse, RJ higher +`.00004422` worse, Rfull more negative `−.09492884` better, Cfull lower `.00008259` better; all8 lines same; n27/n30/n33/n36/n42 variants worse; w5 pass=True, Z10.509473441956604 not guess9.873; PodE w3 baseline only/no root; stale factors flagged. See `submission.md`.
