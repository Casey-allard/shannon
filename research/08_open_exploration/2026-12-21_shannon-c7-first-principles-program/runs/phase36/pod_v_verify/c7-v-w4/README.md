# c7-v-w4 — Phase-36 audit: n21 7D hitting R2/Rφ all positive; min R2 +.050201623218 n9best⊕n6R2min² independently additive; min Rφ +1.011856245252 n9rphi²⊕line; no drop/≤0; Pod S w2/w4 pending

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-178`
Window 2026-12-21 20:08–20:12 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`E36-01..02`, `S36-01..02`, `ALL36-01`) |
| [submission.md](submission.md) | full phase-36 audit report |
| `scripts/audit_n21_direct.py` | independent additive verification n21 direct sums |
| `outputs/audit_n21_direct.out` | independent receipt |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase36; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root absent cutoff, Pod S root absent; Pod S w5 early pass=false pending w2/w4 search outputs.

**n21 7D hitting K≤F7^21:** K size `7^7=823543` nonzero823542 hit `{3,4}`, K⊥ `7^14=678,223,072,849`, uniform p exact P21 u1 minimizer, m=Z/7^14=θ^{−21}, **H−L=14ln7−21lnθ=2.058242447593166**. PG(6,7)137257 points/823542 vectors,42 affine hyperplanes. **No R2≤0/Rφ≤0 and no drop below n9.** w2 17 planes no R2/Rφ≤0; **min R2 `+.05020162321794919` at n9_n6R2min2** D4719, Rφ `1.171275675178975`, R_J `−.015467806187519972`, Rfull `.09951800702588764`, Ea `6.342027070757481`, target `3.734582586697362`; **min Rφ `+1.01185624525192` at n9rphi2_line** D5043, R2 `.6041541863916153`, Rfull `−.01303767395246247`; min R_J `−.06161881001926872` at n12KstarKstar_n9best; min Rfull `−.9871047450347703` at shear_kstar3_line_2 D9453,R2 `.6384457516905586`.

**Independent `outputs/audit_n21_direct.out` (additive, matches w2/w4/w1 ≤1e−12; Rφ w4 ~4e−10 φ):** n9best²⊕line R2 `.09383272862285658`, Rφ `1.1853538125316614`, Rfull `.08760278082623912`, R_J `.03960607088918694`, D4563; n9best⊕n6R2min² R2 `.0502016232179443`, Rφ `1.171275675178975`, Rfull `.09951800702588764`, R_J `−.015467806187519972`, D4719; n9rphi²⊕line R2 `.6041541863916167`, Rφ `1.0118562452519126`, Rfull `−.013037673952462525`, R_J `.4865103573639961`, D5043; H−L21 `2.058242447593168`, Kperp `678223072849`.

**w4 independent partial 6 direct bases:** min R2 `.067784974717` at n15(K*+n9best)+K*/n12K*K*+n9best/n9best+K*+K* D4719 (higher than w2 `.050201623218` because w4 missed n9+2n6R2min; no conflict), min Rφ `1.137074398` at K*³+line D3993,R2 `.173492535013`; elapsed1.3–6.9s. n21 min R2 `.05020162` > n9 `.00629075877`; min Rφ `1.01185625` > n9 `.429682791`; no crossing/drop; no proof.

**Pod S:** w1 direct D4563,P21 verify hit823542/KcapB21=1,H−L `2.058242447593166`; w5 early pass=false pending w2/w4 outputs; w2/w4 search outputs absent cutoff; Pod S root absent. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
