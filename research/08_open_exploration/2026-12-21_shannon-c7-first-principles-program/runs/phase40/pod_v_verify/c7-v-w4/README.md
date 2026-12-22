# c7-v-w4 — Phase-40 audit: seed general n21 G independently verified (D9533, R2 1.082317860029, Rφ 1.594580738673); local searches only modest improvements far above n21/n9 minima; new alt-greedy G independently verified (D8609, R2 1.035291962244, Rφ 1.555506545093); w1 arrives after stale root; no drop/≤0/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-190`
Window 2026-12-21 20:33–20:39 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`E40-01..02`, `S40-01..02`, `ALL40-01`) |
| [submission.md](submission.md) | full phase-40 audit report |
| `scripts/audit_general_G.py`, `scripts/audit_alt_G.py` | independent G hitting/rank/MITM D-trie audits |
| `outputs/audit_general_G.out`, `outputs/audit_alt_G.out` | independent receipts |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase40; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present honest partial; Pod S root absent; Pod S w5 early pass=false pending optimized candidates. **Local searches find only modest improvements far above n21 direct minima R2 `.050201623218`/Rφ `1.011856245252` and n9 minima `.006290758767`/`.429682791149`; no R2≤0/Rφ≤0 and no drop.**

**Independent seed G receipt `outputs/audit_general_G.out`:** G=[I7|C14] rank7; systematic bad set B^7\{0},B={0,1,2,5,6}, size78124; bad0 ⇒ hitting all823542 nonzero; MITM10+11 **D9533**; Ea `8.334282935660706`; Cfull `.018688330382716535`; target `4.907747566648264`; **R2 `1.0823178600285015`, Rφ `1.5945807386725042`, R_J `.7866850631938442`, R_full `−.9278915730253519`, H−L `2.058242447593166`**; matches Pod V≤1e−12.

**Pod E local search:** w2 12 planes (196 single edits/94 hitting/8 eval,2 colperms,40 gen attempts/1 eval),D9277–9567, best colperm_0 D9533,R2 `.917220074911179`,Rφ `1.5648695686282537`; no below flags. w4 partial9 trials/3 hitting+original4 evals: no R2 drop min original `1.0823178600285015`; bestRφ edit_t9 D9237,R2 `1.0991408799765443`,Rφ `1.584913430888796`,Rfull `−.9129460868562176`; w4 R_J placeholder0.0 flagged. **w1 local_search_G arrives20:35:26 AFTER root20:35:16; root “w1 missing” STALE:** best reversed permutation perm[20..0] D9533,R2 `.9805108967167833`,Rφ `1.3993805454649122`,R_J `.658045167088714`,Rfull `−.9278915730253519`; still far above n21/n9 and worse than Pod S perm best; no drop.

**Pod S perm/alt-greedy:** w2 baseline D9533,R2 `1.0823178600289118`,Rφ `1.5945807386885908`; sign flip invariant diff~8.9e−16; evals211 swaps+241 random; **best R2 `.8406751346764949`, best Rφ `1.3957174116133215`**; still above n21 direct/global/n9. **New alt-greedy G independently verified `outputs/audit_alt_G.out`:** rank7,hitting823542,bad0/78124, **D8609**,Ea8.181779370661227,Cfull.01852297966988522,target4.8179439199747245, **R2 `1.0352919622439183`, Rφ `1.5555065450925474`, R_J `.7942995074093426`, Rfull `−.8292007465719826`**, matches w4≤1e−15; improves seed modestly no n21/n9 drop. w4 comparison `direct_best_Rφ=1.053952245685` is another shear ref, not global n21 min `1.011856245252`; still above both. w5 PTC PASS2/2 limited original G; Pod S w5 early false.

No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
