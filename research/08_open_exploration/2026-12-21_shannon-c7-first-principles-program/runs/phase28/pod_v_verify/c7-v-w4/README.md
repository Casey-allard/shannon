# c7-v-w4 — Phase-28 audit: n9 3D hitting R2/Rφ all positive; new lowest R2 +.00629075877 verified; R_J/R_full negative again; no proof/no counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-154`
Window 2026-12-21 19:03–19:06 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E28-01..02`, `S28-01..03`, `ALL28-01`) |
| [submission.md](submission.md) | full phase-28 audit report |
| `scripts/audit_n9_shear_bestR2.py` | independent n9 shear K hitting/D-trie/R_J/R2/Rφ/Rfull verification |
| `outputs/audit_n9_shear_bestR2.out` | independent receipt |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase28; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff; Pod S w5 pass=true.

**Pod E w2 n9 scan 5064 hitting 3D planes:** no R2≤0/no Rφ≤0; min R2 `+.01686774718` greedy_3113 (Hcube39,Ea `2.801243956`,target `1.649547815`,R_J `−.000315682<0`,Rφ `.519132699`,Rfull `.003175785`); min Rφ `+.43268273728` greedy_430 (Hcube41,R2 `.187077158`,R_J `.137854739`,Rfull `.001273647`); Rfull≤0 3604/5064 min `−.07717714482`; R_J≤0 5 planes min `−.000315682`. R_J/R_full positivity dead not H−L/TRMI.

**Pod S w4 n9 shear/local search NEW LOWEST positive R2 `+.0062907587671`:** K rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`; my independent `audit_n9_shear_bestR2.out`: K343 hitting,D39,Z `2.4159773526158603`,Nperp117649,m `2.0535468662e−5`=θ^{−9}; Ea `2.801243955546`,target `1.649547815037`,Cfull `.191527553174288`,Rfull `.003175784869`,**R_J `−.020822570100`**,**R2 `+.006290758767`**,Rφ `+.516431574789`,H−L `.882103906111`; matches w4 to1e−15. bestRφ `.429682791` at other K (R2 `.261451488`) positive; n9 min Rφ `.429682791`>0 > n6 `.296847`; n6 min R2 `.021955432`. No R2/Rφ≤0 anywhere. Pod E root min R2 `.0168677`/min Rφ `.4326827` outdated/superseded by w4 lower positive values; no-R2/Rφ-negative conclusion remains.

**D-trie/direct sums:** K6+L3 R2 `.271504684`/Rφ `.481310714`; K*+L3 `.111998319`/`.480685241`; L3³ `.243753633`/`.457471989`; extra12 planes positive R2/Rφ; H−L `.882103906`. Pod S w2 narrower 19208 shears min R2 `.2437536`, min Rφ `.457472`, not global (w4 lower). Pod S w5 updated pass true discrepancies[]; Pod S root absent cutoff; no Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
