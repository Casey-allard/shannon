# c7-v-w4 — Phase-68 audit: Pod S product outputs are STALE (old n15 D451 `.7000072712166161`), giving `.996854675558` D4961 / `1.129690062366` D18491 — REFUTED relative to final-D563 task. Independently constructed correct final-D563 products: **NEW n21 `.9843323603923451` D6193 rank7** (K15final canonical RREF⊕K6min), brute all823542 nonzero bad0, R2 `.5969902380129779`, RJ `.45385486102483963`, Rfull `−.22680386397920405`, Ea6.99903292394196, target4.12146876540425, Cfull `.02035019262726537`, Z7.832192218161074 — beats old n21 `.9887710714387481` by `.004438711046403` (~0.449%). **NEW n24 `1.1171677472001178` D23083 rank8** (K15final⊕n9C1), hitting5764800 by tensor theorem/factors brute, R2 `.6864869357148959`, RJ `.510593414712446`, Rfull `−.3221194175783082`, Ea8.129929224589787, target4.787411307849974, Cfull `.01150133814127166`, Z10.509473441956604 — beats old D153² `1.1181765605792329` by `.001008813379115`. Both positive not≤0, R2>0, above n9 `.429682791149` by `.554649569243` / `.687484956051`; not global. No Rφ≤0; no proof/counterexample/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase68 · **4 candidates** (`S68-01..03`,`ALL68-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates |
| [submission.md](submission.md) | full phase-68 audit report |
| `scripts/audit_phase68_correct_d563.py`, `outputs/audit_phase68_correct_d563.out` | independent construction/rank/brute K21 hitting/arithmetic additivity of correct D563 products |

## FINAL ANSWER
**Correct final-D563 products are new records: n21 `.9843323603923451` D6193 rank7; n24 `1.1171677472001178` D23083 rank8.** Pod S w1/w2/w4 outputs use stale D451 factor (`.7000072712166161`) and are REFUTED relative to Phase68. Both correct records positive not≤0, above n9; no complete global proof/counterexample for Θ(C7). Corridor unchanged; `α(C7⁴)=108` never upper.

- **S68-01 VALID NEW n21 RECORD `.9843323603923451` D6193 rank7:** K21=K15final D563 canonical⊕K6min `[[1,0,3,4,6,2],[0,1,0,3,2,0]]`; my brute K21 all823542 nonzero bad0, rank7,pivots[0,1,2,5,9,15,16],D6193,Z7.832192218161074,Ea6.99903292394196,target4.12146876540425,Cfull.02035019262726537,R2 `.5969902380129779`,RJ `.45385486102483963`,Rφ `.9843323603923451`,Rfull `−.22680386397920405`,H−L2.058242447593166; matches lead `.984332360392342`/w2 `.392359` within7e−15; beats old `.9887710714387481` by `.004438711046403`; positive not≤0,R2>0,above n9 by `.554649569243`; not global.
- **S68-02 VALID NEW n24 RECORD `1.1171677472001178` D23083 rank8:** K24=K15final⊕n9C1; rank8,pivots[0,1,2,5,9,15,16,21]; hit5764800 by tensor theorem/factors brute; D23083,Z10.509473441956604,Ea8.129929224589787,target4.787411307849974,Cfull.01150133814127166,R2 `.6864869357148959`,RJ `.510593414712446`,Rφ `1.1171677472001178`,Rfull `−.3221194175783082`,H−L2.352277082963618; matches lead/w2 within~1e−12; beats old D153² `1.1181765605792329` by `.001008813379115`; positive not≤0,R2>0,above n9 by `.687484956051`; not global.
- **S68-03 REFUTED/STALE Pod S:** w1/w2/w4 n15 factor D451 `.7000072712166161`, n21 `.996854675558` D4961,n24 `1.129690062366` D18491; worse than current records by `.008083604119`/`.0115135018`; w4 `n21/n24_product_worse True` only for wrong D451; w5 early pass=false stale. Not final-D563 results/new records. Urgent lead warning confirmed.
- No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]`; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ. See `submission.md`.
