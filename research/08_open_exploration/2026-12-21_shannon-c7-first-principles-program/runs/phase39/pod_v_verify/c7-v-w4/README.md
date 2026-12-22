# c7-v-w4 — Phase-39 audit: general 7D n21 hitting construction FAILED/partial; no general K evaluated; arithmetic corrected (expected random uncovered 703.067468927 not ≈233; fixed cover .999146288 not .9997; m* 40.482893822); Pod S greedy residual222; only baselines; no proof/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-187`
Window 2026-12-21 20:28–20:32 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`E39-01..02`, `S39-01..02`, `ALL39-01`) |
| [submission.md](submission.md) | full phase-39 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase39; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present honest failure; Pod S root absent cutoff; Pod S w5 early pass=false pending general/shear candidates.

**General 7D hitting `K≤F7^21` construction FAILED/partial; no general K constructed/evaluated.** Random iid21 expected uncovered **`823542*(5/7)^21=703.067468927` NOT ≈233** (brief error); `(5/7)^21=.000853711734104`; fixed-vector cover `.999146288266` not .9997; Poisson `P(no uncovered)≈e^{−703.07}≈10^{−305.338}`; `m*=ln823542/ln(7/5)=40.482893822` columns. PG(6,7)137257 points/823542 nonzero; 21 cols↔42 hyperplanes; incidences4,941,258 avg multiplicity6.0000073; Kperp `7^14=678,223,072,849`; H−L `2.058242447593`.

**Pod E w4:** random21+single-column repair no convergence; deterministic None after20 sweeps; stochastic killed; **0 general covers evaluated**; crash `AttributeError NoneType.T`; w2 empty, w1 missing. **Pod S w4:** systematic `[I7|C14]` bad set `{0,1,2,5,6}^7\{0}` size **78124**; two greedy trials250 random+80 sparse per step14 steps residual **226/228**; local search200 single-entry+80 random column replacements reduced best residual to **222**; **no zero residual/new hitting** (`new_hitting_from_random_greedy=False`).

**No new R2/Rφ values; baselines only:** n21 direct n12bestR2⊕n9bestR2 R2 `.050201623218`,Rφ `1.171275675`,R_J `−.015467806`,Rfull `.099518007`, hitting823542 verified; shear K18(n9R2²)⊕line s0 R2 `.093832728623`,Rφ `1.185353812532`; n9 minima `.006290758767/.429682791149`; no R2/Rφ≤0/no below n9. **Construction failure is not negative evidence general 7D K cannot beat n9.** Pod E w5 PASS2/2 limited baseline; Pod S w5 early false. General K expected D≈`3^21/7^7≈12700` vs39; coordinate perms preserve hitting not R2/Rφ; triangular shears preserve; no obstruction theorem. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
