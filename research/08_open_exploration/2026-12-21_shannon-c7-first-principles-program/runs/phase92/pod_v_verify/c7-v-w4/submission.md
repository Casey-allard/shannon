# c7-v-w4 — Phase-92 audit snapshot06:42: **NO strict lower n21 order**; PodE w2 closed-lattice candidate is **EXACT TIE baseline**, NOT lower; initial above-baseline print was target artifact. **NO lower n18 Rφ**; secondary R2/RJ lower orders are tradeoffs only. φ/prefix costs validated; **Δ=0 no propagation**. No proof/Θ; corridor unchanged; α(C7⁴)=108 never upper.

**6 entries** S92-01..05,ALL92-01. `submission.json` sha256 `945658b299aa385d1b319d43712e25c87f429549a01da5fefa6cdc8f944b375c`.

## S92-01 — current n21 baseline holds; no strict lower
n21 K rank7,piv[0,1,2,3,4,7,11],D7721,hit823542bad0. Authoritative Rφ `.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405732584`; R2 `.603579007196691502606` positive; RJ `.416168867291879278621`; Rfull `−.468175319138667950983`; Ea7.495250506851113219; target4.4136727443008972736; Cfull.019341592981391743666; Z7.83219221816107049; HminusL=lnZ2.058242447593165337. No strict lower order found; Δ=0.

## S92-02 — n21 order-DP candidate: EXACT TIE baseline; target artifact resolved; closure reduction audited
PodE w2 closed-lattice DP: **NS=108,506 closed states, E=1,391,517 edges, BFS all states maxdepth12**. Initial log target `4.4136727443006292` differed from authoritative/direct target `4.4136727443008973` by ≈2.7e−13, yielding printed Rφ `.94689781016830121` and original order `[0,1,2,3,4,5,6,7,10,20,8,9,12,13,15,11,14,16,17,18,19]`.
- Direct audit_lib trie_float original order: Rφ `.9468978101681431` vs identity `.9468978101681422` → **delta +8.881784197001252e−16 (float tie)**; R2/RJ direct float equal identity; target direct4.413672744300885.
- Our direct Decimal60 original order: Rφ `.94689781016811920848407990385664738689239968677828002731686` vs identity `.94689781016811920848407990385664738689239968677828002731685` → **tie to rounded60 digits**; w1 independent Decimal230 diff **−6e−229 exact tie**.
- w2 rerun same closed oracle: identity_total `5.3605705544690307`, opt_total `5.3605705544690299`, **dpopt−id = −8.88e−16 float tie**; updated order `[0,1,2,3,4,5,6,7,8,9,12,13,15,18,10,11,14,16,17,19,20]` direct float Rφ delta0.0 vs identity; R2 `+.0001097786344184`, RJ `+.0000959246775469` slightly worse. Slack states≤1e−14=20, edges≤1e−14=67, approx closed chains within1e−14=40.
- **Closure reduction validation/code findings:** pair agreement masks `m_ij`; closure `Cl[S]=AND_{m⊇S} m_ij` via superset AND zeta transform; closed sets fixed points; cost depends only on prefix partition `P_S`, determined zero-cost coords reinserted after transition; code checks root/full IDs, BFS coverage, permutation; quotient exact for additive prefix costs; no heuristic pruning. DP uses double costs, tie tolerance diagnostic only; exact Decimal resolves no strict lower. **Classification: exact tie baseline, NOT lower, no above-baseline Rφ, Δ=0.** PodS w3 full `order_dp21` still running snapshot; PodE w1 heuristic best `.946897810168243` above baseline.

## S92-03 — n18 exact order DP: identity Rφ global optimum; R2/RJ secondary tradeoffs only
PodS w1/w2 full n18 D2069 DP over **2^18=262144 subsets**: Rφ mincost w1 `4.5652226746674396`/w2 `4.56522267466749`, count **362880=9!**, optimal identity prefix[0..8] + arbitrary suffix9..17. R2 mincost w1 `3.8801554444900104` order `[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17]`; RJ mincost w1 `3.7782025303361424` order `[3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,15,16,17]`.

Our independent direct full trie:
| order | Rφ | R2 | RJ | Rfull | Ea | target | Cfull | Z | HminusL |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| identity | .82014870366003 | .52100835650497 | .37155022607157 | −.36613454723494 | 6.35984342419452 | 3.74507397100747 | .03408358381113 | 5.83694656835274 | 1.76420781222271 |
| phi suffix reversed | .82014870366003 | .52100835650497 | .37155022607157 | −.36613454723494 | 6.35984342419452 | 3.74507397100747 | .03408358381113 | 5.83694656835274 | 1.76420781222271 |
| R2-opt order | 1.03369668395250 | 0.13508147348256 | 0.03929616624797 | -0.36613454723494 | 6.35984342419452 | 3.74507397100747 | 0.03408358381113 | 5.83694656835274 | 1.76420781222271 |
| RJ-opt order | 1.03295329976997 | 0.16295674200215 | 0.03312855932843 | -0.36613454723494 | 6.35984342419452 | 3.74507397100747 | 0.03408358381113 | 5.83694656835274 | 1.76420781222271 |

**R2-opt order worsens Rφ by +.21354798029248; RJ-opt order worsens Rφ by +.21280459610995.** Secondary R2/RJ lower only, not Rφ records; Rfull/Ea/target/Cfull/Z/HminusL unchanged. Δ=0 no propagation.

## S92-04 — φ(C), prefix cost and floating/coverage audit
φ(C)=min Shannon entropy over 7-symbol distributions with collision C; two-valued extremizer m=2..7,k=1..m−1: d=sqrt((mC−1)/(k(m−k))),a=(1−k d)/m,b=a+d,H=−k b ln b−(m−k)a ln a; φ(1/7)=ln7, φ(1)=0. Prefix cost `cost(S,j)=Σ_parent gm φ(Σ_c(cm/gm)²)`; Rφ=Σ transitions−target; R2/RJ analogous. Direct n9 D47 orders identity/reversed/permuted matched direct trie Rφ/R2/RJ within **≤8.88e−16**. n18 two workers full2^18 coverage agree mincost/tie family; w1 collision_masks242948/262144, w2 per-level counts partition all subsets. n21 closure quotient as above; exact Decimal resolves float tie. My optional own n9 small DP was not completed/stopped; no claim from it. No heuristic pruning unsoundness in closed quotient; target mismatch caused initial printed artifact.

## S92-05 — propagation conditional: Δ=0, no changed records
No strict lower n21 Δ=0 and no lower n18 Rφ → **NO propagated records**. Contingent formulas if Δ>0: n30,n39,n36,n33,n48 one n21 copy →−Δ; n42,n51,n57,n60 two copies →−2Δ; n21^k k copies →−kΔ; Phase91 periodic A n27new⊕k n21 →−kΔ; B n9⊕k n21 →−kΔ; n27/n18-only records unaffected by n21 order. Since no lower, current values unchanged: n30 `1.365863097384830186889…`; n48 `2.1860118010448583527468…`; n42 `1.893795620336238416…`; n51 `2.3127609075529493954…`; n57 `2.5812805763872247363…`; n60 `2.7139443239962665828…`; all Phase91 families unchanged. No new records; no Δ.

## Verdicts
| id | verdict |
|---|---|
| S92-01 | VALID n21 baseline holds; no strict lower; Δ=0 |
| S92-02 | VALID n21 order candidate EXACT TIE baseline; target artifact resolved; closure reduction sound; NOT lower/no propagation |
| S92-03 | VALID n18 exact order DP: identity Rφ optimum, 9! suffix family; R2/J secondary tradeoffs worsen Rφ >.21; not records |
| S92-04 | VALID φ/prefix costs matched direct trie≤8.9e−16; n18 full coverage/ties; closure quotient exact; target/floating resolved |
| S92-05 | VALID Δ=0 no propagation; contingent copy-count formulas; current records unchanged |
| ALL92-01 | FINAL snapshot06:42: NO strict lower n21/n18 Rφ; no new records; PodS w3 full DP pending; no proof/Θ; corridor unchanged; α(C7⁴)=108 never upper |

## Receipts
- `outputs/audit_n21_candidate_order.out` — direct float/Decimal60 n21 identity/original/updated candidate orders
- `outputs/audit_phase92_n18_order_direct_clean.json` + `.out` — direct n18 Rφ/R2/J orders
- `outputs/validate_order_dp.out` — direct prefix-cost validation n9 (partial own small DP not completed)
- `outputs/audit_phase92_summary.json`
- `scripts/audit_n18_order_dp_direct.py`, `scripts/validate_order_dp.py`, `scripts/build_submission92.py`
- `submission.json` — **6 entries** S92-01..05,ALL92-01; sha256 `945658b299aa385d1b319d43712e25c87f429549a01da5fefa6cdc8f944b375c`
