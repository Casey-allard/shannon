# c7-v-w4 — Phase-38 audit: M≥3 theory/hull geometry valid; w5 exact triple grid minima at endpoints (uniform3 1.33336/1.63635); w1/w2 small exact tests negative arrive after stale root; Pod S familyB/multi no drop; full M≥3 optimization incomplete

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-184`
Window 2026-12-21 20:20–20:25 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E38-01..03`, `S38-01..02`, `ALL38-01`) |
| [submission.md](submission.md) | full phase-38 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase38; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present honest partial; Pod S root absent; Pod S w5 early pass=false pending w1/w2/w4.

**M≥3 theory/hull geometry valid:** P9 face, `m=θ^{−9}` constant, cross `θ^{−9}`, `Z0=2.415977352616`; row law `μ_{k,x}=W_d1/Z0`; H−L concave≥`.882103906111`; 12 crystals pairs66(58 rank6/343,8 rank5/2401); triples220 rS`{7:9,8:91,9:120}` cosets7057–351919 (min n9best+n9Rφmin+n9scan_greedy_100, rS7,dimL2,L49; max generic); quads495 rS`{8:4,9:491}` cosets65197–468595. **No R2/Rφ convexity/quasiconcavity/vertex-min theorem; Carathéodory no force; no theoretical obstruction interior M≥3 drop.**

**No R2≤0/Rφ≤0 and no value below n9 R2 `.006290758767`/Rφ `.429682791149` in completed M≥3 evals; full optimization NOT completed.** w5 independent exact M=3 triple K1 n9best,K2 n9Rφmin,K3 rows `[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`: new hitting342/342; rank sum5,L dim4 size2401,quotient49,139 cosets,Z0 `2.415977352616`; endpoints `.006290758767/.516431574789`,`.261451487651/.429682791149`,`.383500767848/.660584614714`; pair slices `.650018827861/1.035452667144`,`.939978155608/1.256519525908`,`.850674145693/1.107898941649` reproduce Phase37; **uniform3 R2 `1.333360593110`/Rφ `1.636345882000`**; 15-grid `.25` minima at pure endpoints R2 `.0062907587671050536`,Rφ `.42968279114912966`; interiors high; Zerr≤3.1e−15; PTC PASS3/3.

**w1/w2 small tests arrive after root (root stale):** root20:22:46 says w1/w2 did not deliver; w2 `01_m3_mix_search`20:22:49 and w1 `mixture_multi`20:22:50 arrive after. w2 lowest-coset triple n9best,n9Rφmin,n9scan_greedy_100 cosets7057,7 evals: any≤0 false,minR2 `1.1050336017738602`,minRφ `1.464866039324861`,below-n9 false; uniform triple `1.41449761854/1.73088196712`; pair_check `.9399781556079723/1.256519525907689`. w1 triple n9best,n9Rφmin,n9localRφ classes7057 endpoints `.0062907587671055/.5164315747890067`,`.26145148765148196/.429682791149131`,`.13676212017765743/.46407611506135793`; pairs `.939978155607974/1.256519525907691`,`.8924122647926249/1.2288211743040578`; uniform triple `1.380745966/1.6946899`; dirichlet[]; best endpoints; remaining loop stopped. w4 endpoints only zero M≥3 weights. Partial only no proof.

**Pod S:** familyB49 shears all hitting bestR2 s(1,6) `.006290758767103055`=baseline, bestRφ s(1,2) `.4770951150395357`>global `.429682791`; familyB m5 equal R2 `1.671382072`/Rφ `2.025296816`, random20 best `.790997840843/1.09580235553`; w4 tested21 pure49 baseline, common_mix bestR2 `.308651380494` at m3 `[[1,6],[4,2],[4,0]]`,Rφ `.555618999402`,Rfull `−.046298888848`,no_lower_R2 True/no_lower_Rφ True; w1 validate pairs/familyC present; w2 final pending; w5 early pass=false; Pod S root absent. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
