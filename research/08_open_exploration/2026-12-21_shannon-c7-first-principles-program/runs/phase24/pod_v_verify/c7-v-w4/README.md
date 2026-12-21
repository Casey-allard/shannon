# c7-v-w4 — Phase-24 audit: B1 wider min .1703205/no negative; concavity unproved; old SDP scaling invalid corrected; corrected SDP unsolved; w5 pending

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-142`
Window 2026-12-21 18:34–18:38 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E24-01..02`, `S24-01..03`, `ALL24-01`) |
| [submission.md](submission.md) | full phase-24 audit report |
| `outputs/audit_scaling_b1.txt` | receipt recording B1 minima and SDP scaling correction arithmetic |

## FINAL ANSWER
**No complete proof of Θ(C7) exists in audited phase24; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff.

**Pod E B1:** no B1≤0; new sampled min **`.1703205175864`** at w2 LP_1 support25 (EC `[.66397660,.84252001]`, target `.3231828657`, B2 `.2391763521`, RJ `.2576833623`), below prior `.17877708`; w4 800 vertices min `.171582641566` V125; w3 corrected 250 vertices min `.180068997`; p2 `.181092201`; 22 points below prior min; slopes p2 `.81052–1.12381`; SLSQP/Powell return p2 not LP_1; p2 remains min B2/RJ `.2261146694/.2346965315`; B1 min differs. w3 198/198 segments concave-like unproved; B1 rational formula exact; no concavity theorem/vertex enumeration/SOS/Handelman/Lasserre/interval B&B/dual; no global P2 proof/no counterexample. w3 initial p2 evaluator bug corrected final; w5 PTC PASS old `.17877708` min superseded.

**Pod S SDP:** Phase23 target scaling correction valid: old `A1=u1*adj`, old target `=u1*true`, old L `=true L+(1−u1)Ttrue`; diffs uniform `.2757209952`, p1² `.1227073867`, p2 `.1017004595`, w4 vertex `.1486793925`; old values invalid/not certificates. Corrected polynomial identity errors≤`1.55e−15`; corrected arrays/values match; corrected SDP sizes `2925×16250`, 16250 Gram vars,50 blocks25,nnz391950,L_const `.9591810653`, but **STILL NOT SOLVED**: no corrected solver status/objective/Gram/PSD eigenvalues/gap/dual; **w5 verify pass=false audit_complete=false pending SDP solution**; no SOS/SDP certificate/rigorous lower bound. Pod S root absent cutoff; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
