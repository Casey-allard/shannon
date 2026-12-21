# Pod S — Phase 14 LEDGER (task-113, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN, RETRACTED. All writes
under `runs/phase14/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AB1 | Target graph G=Q_(1,1,2,3) | VERIFIED (w1,w2,w5) | 343v degree80 edges13720 simple/symmetric/connected; adjacency matches A_E_1123.npy spectrum diff1.1e-13; inertia(113,230,0); λmin−17.21744, λmax80. α=15 exact Phase12 Pod V MILP; witness [42,47,69,77,82,146,154,159,174,231,236,251,264,308,328] zero conflicts. |
| AB2 | θ,θ′,spectral bounds | VERIFIED (w4,w5) | θ(G)=17.3074561721845; θ′=θ (w4 corrected θ=17.30745617218466,θ′=17.307456172184615; w5 agrees1.3e-13). θ′(G²)=θ(G²)=θ(G)²=299.548039152 (X_G⊗X_G feasible). Inertia G²(43705,73944,0), λmin−1314.6126, λmax6400; inertia bound43705,Hoffman20048 useless; α(C7^8) theta ceiling floor14677/49→299 same. α(G²)∈[225,299]. w4 S_size81 typo flagged (should80). |
| AB3 | Product baseline/lift | VERIFIED (w2,w3,w5) | A×A size225 zero conflicts (w2 all25200 pairs checked; w5 verified); H²-invariant lift 49*225=11025 independent words in C7^8 verified w5. Targets m226→11074,m248→12152. |
| AB4 | Search for >225 | NEGATIVE (not exhaustive) | w2 ILS ~110s destroy-repair k1-8 + random row choice: no >225; all225 single-removal greedy refills none>225; baseline maximal N_closed(A)=all343; outside neighbor counts 1:2,2:52,3:115,4:82,5:50,6:19,7:7,8:1. w3 46 max sets private-neighbor max independent≤1, single-row reduction gain≤0. No construction>225. |
| AB5 | Row-fibre cliques/LP/MILP | VERIFIED upper, too weak | 14798 maximal cliques sizes7:4851,8:2058,9:3430,10:1715,11:1029,12:686,13:686,16:343; clique number16. LP upper321.5625; MILP120s incumbent310(0:52,1:272,2:19), dual upper320, gap.03226. Best row-fibre upper320 >225 and >θfloor299; scalar row counts only; incumbent not realizable code. Clique list saved. |
| AB6 | w4 earlier buggy draft | RETRACTED | w5 flagged earlier 01_theta_prime with S_size81/theta′6797.59/19.8; w4 corrected current file; stale discrepancy removed, residual S_size typo flagged only. |
| AB7 | w5 audit | PASS (core) | pass true core_checks_pass true: reconstruction matches A_E1123, α witness zero conflicts, product225 zero conflicts, lift11025 independent, θ match; w4 corrected accepted; S_size typo flagged; no w2/w3 search>225 witness. |
| AB8 | **code ≥226 or ≥248** | **OPEN/not found** | best225 product; no witness; search incomplete. |
| AB9 | Exact α(G²)/upper<299 | OPEN | 225≤α≤299; θ/θ′ upper299.548; rowfibre320; no proof product optimal; stronger SDP/column constraints needed. |
| AB10 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no new C7^8 record (11025<12152 target); no finite-only Θ claim. |

## One-line Phase-14 outcome
No Q_H² code >225 found: product225 lifts to11025 C7^8 words; targets226/248
not reached. Upper θ²=299.548 (θ′=θ², floor299); inertia/Hoffman useless;
row-fibre clique LP321.56/MILP dual320 too weak; structural single-row moves
gain≤0 (46 sampled max sets). Exact α(G²)∈[225,299] open; search not
exhaustive. Corridor unchanged.
