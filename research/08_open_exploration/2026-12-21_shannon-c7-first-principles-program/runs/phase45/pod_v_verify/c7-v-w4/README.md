# c7-v-w4 — Phase-45 audit: NEW BEST n12 R2 .013283064285307233 at Pod S w2 refined nonproduct K (independently verified: rank4,hitting2400 bad0,D171,Rφ .638258822395,R_J −.059821711058,R_full −.200704186987); below original .04042893/n6 a .02195543/2a .04391086 but ABOVE n9 b .006290758767; no Rφ drop; Pod E root best .01939079 outdated/superseded; no R2/Rφ≤0/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-205`
Window 2026-12-21 21:14–21:18 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E45-01..03`, `S45-01..02`, `ALL45-01`) |
| [submission.md](submission.md) | full phase-45 audit report |
| `scripts/audit_n12_order.py`, `scripts/audit_n12_refined.py` | independent n12 K rank/hitting/D-trie audits |
| `outputs/audit_n12_order.out`, `outputs/audit_n12_refined.out` | independent receipts |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase45; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present honest partial; Pod S root absent; Pod S w5 early pass=false pending.

**NEW BEST n12 R2 `.013283064285307233` at Pod S w2 refined nonproduct K** rows `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]` (swap3↔4+edit row3 col6=5). **Independent `outputs/audit_n12_refined.out`:** rank4,num_codewords2401,hitting_bad0,**D171**,Ea `4.128111492897207`,Cfull `.10750839906863437`,**R2 `.013283064285295243`,R_J `−.05982171105843692`,Rφ `.6382588223950365`,R_full `−.20070418698672698`**; matches w2 reported R2 `.013283064285307233`,Rφ `.638258822403627`,R_J `−.059821711058423155`,Rfull `−.20070418698672698` ≤1e−14. **New R2 below original `.04042893`, n6 R2min a `.021955432225`, 2a `.04391086445`; but ABOVE n9 b `.006290758767` by `.006992305518`; positive.** **Rφ `.638258822395` ABOVE prior n12 best `.573899143626`/n9 `.429682791149`; no Rφ drop**; order best Rφ `.597010956279`, refine best Rφ `.602250733694` also > `.573899143626`; n12 Rφ best remains `.573899143626`. Rfull negative allowed relaxation; H−L positive. **Pod E root best R2 `.019390791170` at swap(3,4) (written21:16:10) is OUTDATED/superseded by Pod S w2 refined `.013283` (output21:15:14)**; positive lower no contradiction to no≤0/no below n9. More K9 bases scans incomplete coverage gap; no global order-min/all-n proof/counterexample.

**Original nonproduct n12 witness independently verified (`outputs/audit_n12_order.out`):** K12 rank4,2400 nonzero hit bad0,D149,Z `3.2418318034649185`,Ea `3.843092805524691`,target `2.263053643645233`,Cfull `.11102302226680161`; R2 `.04042893361482536`,R_J `−.003234735523702792`,Rφ `.6619989804046229`,Rfull `−.06503595227842807`; matches Pod V lead/w2/w4≤1e−13; below 2a `.04391086445084058` by `.00348193083581256`; Rφ above prior n12 best .573899143626/n9 .429682791149.

**Order optimization (`outputs/audit_n12_order.out`):** all66 swaps best R2 **`.0193907911701241`** at swap(3,4) perm `[0,1,2,4,3,5,6,7,8,9,10,11]`,Rφ `.6470151951342253`,R_J `−.020930932166689065`,Rfull `−.06503595227842807`; best single-swap Rφ **`.6133814474277242`** at swap(3,6) perm `[0,1,2,6,4,5,3,7,8,9,10,11]`,R2 `.10849890012092533`; **hill Rφ `.5970109562787642`** at perm `[0,1,2,5,6,4,3,7,8,9,10,11]`,R2 `.16449530878734997`,R_J `.11194438625584446`. Pod E w2 eval2200 perms minR2 `.019390791170124544`,minRφ `.5970109562787647`; Pod E w4 all66+hill+24 restarts+6000SA killed; Pod S w4 local `lower_R2_baseline=True,lower_Phi_baseline=True,lower_Phi_global=False`; no R2/Rφ≤0; best Rφ `.5970109562787651` still > prior n12 `.573899143626` by `.02311` no drop. Pod E w1 `n12_order_opt.json` truncated/invalid JSON flagged; w5 PASS3/3 report present. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
