# c7-v-w4 — Phase-71 audit: NO genuine lower than current n18 D2069 `.8201487036600299` at monitor/completion; NO Rφ≤0. Baseline holds: rank6,pivots[0,1,2,3,5,9],hit117648bad0,D2069,R2 `.5210083565049737`,RJ `.3715502260715797`,Rfull `−.3661345472349429`,H−L1.764207812222712,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,Z5.836946568352741. S w4 506 evals/488 unique best baseline delta0.0 belowFalse/le0False wall165.41; S w1 partial props650 valid277 raw high4.26e−14 rounding; S w2 coarse high3.16e−12 rounding,orders1922 best identity,bestR2 `.2130025` Rφ `.9088837` tradeoff,edits432/205 tie,2entry58/12 `.83626`,row30/1 `1.04583`; S w5 pass=True complete=True; rootS present complete. PodE w1 polish baseline (w18 diff−1.8e−15 rounding); PodE w2 eight roles ALL COMPLETE TRUE wall418.36–420.49 at00:42:48, exact baseline no lower; PodE w5 exact baseline audit; E root not observed. Old seeds allowed warm starts; old D1689/.839975619 and intermediates D2101/.823466/.820161 remain superseded/stale if final. NO proof/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase71 · **4 candidates** (`S71-01..03`,`ALL71-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates |
| [submission.md](submission.md) | full phase-71 audit report |
| `scripts/build_submission.py`, `outputs/audit_phase71_summary.json` | cross-pod candidate/state/log comparison, rounding/stale flags, completion receipt |

## FINAL ANSWER
**No genuine lower than current n18 D2069 `.8201487036600299` at monitor/completion; no Rφ≤0; no complete global proof/counterexample for Θ(C7).** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper.

- **S71-01 VALID baseline holds:** canonical K18 D2069 rank6,piv[0,1,2,3,5,9],hit117648bad0,D2069,R2 `.5210083565049737`,RJ `.3715502260715797`,Rfull `−.3661345472349429`; S w4 506 evals/488 unique best baseline delta0.0 belowFalse/le0False wall165.41; S w1 partial props650 valid277 sec91.58 raw+.4.26e−14 rounding,validation rounding; S w2 coarse+3.16e−12 rounding,orders1922 best identity,bestR2 `.2130025` tradeoff `.9088837`,edits432/205 tie,2entry58/12 `.83626`,row30/1 `1.04583`; S w5 pass=True complete=True; rootS present complete; positive>n9.
- **S71-02 VALID PodE baseline/monitor:** PodE w1 polish w18 `.8201487036600281` diff−1.8e−15 rounding,others baseline wall~220s,swaps153/insertions306/reversals153/single432 feasible205 none below; **PodE w2 eight roles w0,w1,w2,w3,w6,w8,w9,w18 ALL COMPLETE TRUE at00:42:48, wall418.36–420.49s**, exact baseline `.8201487036600299` D2069, no lower; PodE w5 exact Decimal baseline audit; PodE w3 verify; E root absent. Old seeds allowed; old D1689/D2101 intermediates superseded.
- **S71-03 VALID docs/audit/Q_H²:** S root complete no lower/≤0; w5 pass=True complete=True semi-audit rounding only; no stale final result; no Pod A/L/T; no Q_H² updates; product225/`α(G²)∈[225,299]`; θ′ no improvement; α108 never upper; no Θ. See `submission.md`.
