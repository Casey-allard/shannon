# c7-v-w4 — Phase-73 audit: independently verified **NEW genuine n21 ORDER record `.9677050396321629` D7317 rank7,piv[0,1,2,3,4,8,12],hit823542bad0** via order `[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` (swaps (4,5),(1,2),(2,3)), K_ordered=K_original[:,perm], identity order. Baseline identity `.9694505041325812` verified full-kernel D7317,Z7.832192218161073,Ea7.405797397545262,target4.360997153261568,Cfull.019411015709756927,R2 `.6109684990837607`,RJ `.4487924565640098`,Rfull `−.4190825992904488`. Ordered record: Rφ **`.9677050396321629`**, R2 `.6110491316828464` (**regresses upward `+.00008063`, still positive**), RJ `.44878989371894207` (slightly improves), Rfull/Ea/target/Cfull/Z/D unchanged; beats identity by `.0017454645004183`, intermediate swap45 `.9689125033620138` by `.00120746372985`, old product `.9726393666136803` by `.00493432698152`; still POSITIVE not≤0, far above n9 `.429682791149` by ~`.538022248483`; NOT below n9, not global. Order-only local hillclimb/non-exhaustive21!/no SA chains S w1; matches S w1/w5 within3e−15. S w2 edits/rows worse; PodE w1 long searches running baseline at01:11:42; PodE w2 no search states. NO proof/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase73 · **4 candidates** (`S73-01..03`,`ALL73-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates |
| [submission.md](submission.md) | full phase-73 audit report |
| `scripts/verify_n21_D7317.py`, `outputs/audit_phase73_D7317_clean.json`, `.out` | independent full MITM baseline D7317/rank/hitting/hist/EC |
| `outputs/audit_phase73_bestorder_clean.json`, `outputs/audit_phase73_bestorder_clean.out` | independent full-D order re-eval + brute permuted K for new record |
| `outputs/audit_phase73_summary.json` | complete summary/receipt |

## FINAL ANSWER
**New verified n21 order record `.9677050396321629` D7317 rank7, above n9, positive.** Full-kernel baseline identity `.9694505041325812` verified. R2 regresses slightly upward (positive), RJ slight improves, Rfull/Ea/target/Cfull/Z/D unchanged; order-only local hillclimb/non-exhaustive21!, not global proof/Θ. Corridor unchanged; α(C7⁴)=108 never upper.

- **S73-01 VALID baseline:** rank7,piv[0,1,2,3,4,8,12],brute823542bad0,D7317,Z7.832192218161073,Ea7.405797397545262,target4.360997153261568,Cfull.019411015709756927,R2 `.6109684990837607`,RJ `.4487924565640098`,Rfull `−.4190825992904488`,Rφ `.9694505041325812`; hist sums7317/EC match.
- **S73-02 VALID NEW ORDER RECORD `.9677050396321629`:** perm `[0,2,3,1,5,4,6..20]`; independent full-D order eval+brute: rank7,hit823542bad0,D7317,R2 `.6110491316828464`,RJ `.44878989371894207`,Rfull same; matches S w1 `.967705039632162`/w5 `.9677050396321647`; beats identity by `.0017454645004183`,swap45 `.9689125033620138`,old product `.9726393666136803`; positive not≤0 above n9 by~`.538022248`.
- **S73-03 VALID other/monitor:** S w2 one-swap `.9689125033626755` intermediate,edits24/9 best `1.037` worse,rows worse; S w4 baseline+swap45; S w5 pass=True complete=True; rootS updated record; PodE w1 smoke baseline/six runs baseline,long-search states running baseline at01:11:42; PodE w2 no states; w3/w5 baseline; no stale old factors as current; no Q_H²/108/Θ overclaim. See `submission.md`.
