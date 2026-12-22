# Pod S / W3 Phase 99 — rank≥2 / multi-coset F2 rate search + n63 outer-A audit

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase99; parent `c7-pod-s`) |
| scope | `runs/phase99/pod_s_spectral/w3_multicoset_rate/` only |
| status | complete audit; **no rank≥2/multi-coset map or n63 outer-A candidate below gamma21=.04507545880914533**; explicit B n21/n30new rank2 searches worse than single; n63 outer-A corrected pure-kernel bound **>target**, w2 Phase99 structured confirms no rate lower; earlier invalid rank2 output (.026 rate) was due signed-digit category filter missing -1; fixed and rerun; current outputs/JSON are valid |

## 0. Baseline / exact target

Phase98 exact baseline single-col A=n21 at p*=.5260475418008436: `rate=0.045075458809145327895062...`, below rounded target `.04507545880914533` by ~2.105e−18 (roundoff only, not genuine new lower). Exact R21 coset table: c=0 .946897810168; c=±1 .946302473908(min); c=±2 1.025850155; c=±3 1.070974172; only ±t* below R0. Ideal n21 lower bound .946302473908/21=.045062022567<target.

## 1. General rank≥2 / multi-coset formula

For F2 `K_new=[[U,K_A],[K_B,0]]`, y∈D_B weighted p_B, D'={(y,x):x∈T_A(−Uy)}. With Z_A constant:
* `c_A(U)=Σ_y p_B(y) R_A(−Uy)`, `R'=R_B+c_A`, incremental rate `c_A/nA`;
* output pmax `H_{A,U}(μ)=max(pmax_B, max_k Σ_t μ_t q_{A,t}[k])`, where μ_t is distribution of t=−Uy and q_{A,t}[k] conditional coordinate-nonzero probability in coset t. For rank1 `U=t_A⊗w`, t=ℓ_w(y)t_A; distribution π_c over c∈F7; generalized H iterates p→H(p); rate `Σπ_c R_A(c t_A)/nA`. Rank≥2 U maps y to F7^rA; target distribution μ over its image; same formulas; only coset ±t* below R0 means to lower rate, mass must be concentrated on ±t* with tiny bad cosets. Penalty condition n21: `p1 −132.7 p2 −208.4 p3 > p_req≈.526`; any rank≥2 linear image of a full-support ternary B that keeps all sign combinations in {0,±t*} must have columns collinear with t* (rank1 effectively); otherwise sign combinations hit higher cosets.

## 2. Rank2 search on explicit B (VALID current results)

D sets use signed digits {-1,0,1}. Categories for pair (i,j) over all 9 signed combinations; weights sum to1 (verified by construction; previous invalid run filtered 0,1,6 and missed -1; **withdrawn**). Structured rank2:
* **collinear** u_i=c1 t*, u_j=c2 t*, c1,c2∈1..6 (scalar linear functional) evaluated exact tab[c1 a+c2 b];
* **noncollinear** u_i=c1 t* (c1∈1,2,3,6), u_j=v from 7 standard basis vectors + 5 random F7^7 not collinear t*; exact R21 coset spectrum lookup.

**B=n21 D7721** (pmax .4968534945908336, all C(21,2)=210 pairs):
* single-coordinate best j10: c=.946602015266923, rate **.045076286441282046 > target**.
* rank2 collinear best c=**.9467461486601142**, rate **.045083149936195915 > target** (params pair(11,16),c1=1,c2=2).
* rank2 noncollinear best c=**.9884446176155532**, rate **.047068791315026344 > target** (pair(4,11),c1=6,vi=0).
* no below-target map.

**B=n30new D355543** (pmax .5101904411334428, 70 sampled pairs):
* single j22 c=.9465940752990497 rate **.045075908347573794 > target**.
* rank2 collinear best c=**.9467461486601142**, rate **.045083149936195915 > target** (pair(20,26),c1=1,c2=2).
* noncollinear best c=**.9884487721490696**, rate **.04706898914995569 > target** (pair(13,20),c1=6).
* no below-target map.

Coverage/limits: B n24new D22755 not separately rebuilt in this compact run (Phase99 w1/w4 general search covers other B; no claim); rank2 search structured (all pairs n21, sampled pairs n30new, finite vector list) not exhaustive all U∈F7^{7×nB}. Every valid tested map worse than single-coordinate; no rank2 below gamma. Baseline single-col exact rate remains .045075458809145327895… (rounding-level below target only).

## 3. n63 outer-A audit

Current n63 record R=2.8400864301790016 (A=n21 top,B=n42new, pmax_B=.5227389042557564); target R63=63*gamma=**2.8397539049761558**; current above by .0003325252.
* **Corrected outer A=n42,B=n21 pure-kernel bound:** for B=n21 atom, R_B=R21(0)=.9468978101682337; any outer F2 A=n42 has c≥min R42coset=1.8929044891785722, so **R63_outer ≥ R21(0)+minR42 = 2.839802299346806 > target2.839753904976156 by .00004839437**. Therefore **even ideal coset mapping with pure n21 kernel B cannot beat gamma**. Phase98 bound `minR42+minR21=2.839206963` was double-optimistic: it used min R21 coset as if it were the kernel base R_B; kernel B=n21 base is R21(0), not R21min. This correction is key.
* **w2 Phase99 structured exact (read-only cross-check, outputs/02_summary.json):** current nested A=n21,B=n42 structured coset min **2.8394910939225193** (only delta21=.000595336 from R0); effective rate at p* **.04507576595247 > gamma by3.071e−7**, required p=.5585502307 >p*. Blockdiag K42⊕K21 min achievable **2.8392069630890404**; effective rate at p* **.04507573468658 > gamma by2.759e−7**, required p=.5406445685 >p*. No rate lower; no record/propagation. (Current n63 A=n21,B=n42 at pB=.5227389 incremental rate ≈.04507555 > gamma.)
* Standardized n42 structured q34 nonzero prob .5227389043<p*, R42_0=1.89349982543634,R42min=1.8929044891785722; validated w2 ranks K63/Kbd=21.

No candidate below gamma validated; no new record/propagation. Recurrence-only; no Θ overclaim/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 4. Files

* `scripts/01_rank2_n63.py` → `outputs/01_rank2_n63.json` (+log): rank2 cost tables/results, n63 corrected bound & w2 cross-check. Current outputs are post-fix VALID (previous signed-digit bug withdrawn; no fake .026 rates).
* Pinned Python; no git/installs/pycache/outside writes.
