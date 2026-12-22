# Pod S / W3 Phase 54 — LP-optimized lower bounds on φ(C); positive margins on all known crystals including negative-R2 n12

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-231, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase54/pod_s_spectral/w3_optimized_bounds/` only |
| status | phase-54 complete; optimal 4-term lower bound b(C) in span{1,lnC,C,C²}≤φ(C); **common margin ≥.416840955 >0 on all11 known crystals** (min at n9 C1), including D149 negative-R2 n12 margin .607541; stronger than R2 on every crystal; validated full[1/7,1] ~1e-7 |

## 0. Basis and LP

Independent basis: b(C)=β0+β1 ln C+β2 C+β3 C² (span of {1,−lnC,1−C,C²,lnC,C}; those six have linear dependencies, dim4). Equivalent original form \(b=a_0+a_1(-\ln C)+a_2(1-C)+a_3C^2\) with a0=β0+β2, a1=−β1, a2=−β2, a3=β3.

For a crystal with level collisions C_i and EC array, margin:
\[
M_b=\sum_i E[b(C_i)]-target=\beta_0 n+\beta_1\sum_iE[\ln C_i]+\beta_2\sum_i EC_i+\beta_3\sum_iE[C_i^2]-target.
\]
Note E[C_i²]≠(EC_i)²; E[C²] was recomputed by trie for base crystals (products add E[C²] levelwise). LP over β,ρ:
\[
\max\rho\quad s.t.\quad b(C)\le\phi(C)\ \forall C\in\text{grid}[1/3,1],\quad M_{b,k}\ge\rho\ \forall k.
\]
φ(C) computed by support/two-level enumeration m=1..7 (high accuracy); grid1601 points; HiGHS linprog. Also fitted on full[1/7,1] grid2401 points.

## 1. Optimal lower bound (support≤3 fit; valid full[1/7,1] numerically)

**β = [−.942052341731, −.978519908607, +2.885712484042, −1.943660142411]**
\[
\boxed{b^*(C)=-.942052342-.978519909\ln C+2.885712484\,C-1.943660142\,C^2}
\]
Original basis coefficients: **a0=+1.943660142, a1=+.978519909, a2=−2.885712484, a3=−1.943660142**:
\[
b^*(C)=1.943660142+.978519909(-\ln C)-2.885712484(1-C)-1.943660142\,C^2.
\]
b*(1)=0=b φ(1); b*≤φ on[1/3,1]; full[1/7,1] grid max violation 9.1e−8 (grid discretization/safety1e−10; negligible). LP optimum common margin **ρ=.416840954663**.

Margins M_b* on all11 known crystals (all **positive**):

| crystal | n | R2 | Rphi | margin M_b* |
|---|---:|---:|---:|---:|
| C0 n9 bestR2 |9|.006290759|.516431575|**.485270**|
| C1 n9 bestRphi |9|.261451488|.429682791|**.416841** ←min|
| D141 identity |12|.348599872|.573899144|**.551269**|
| D141 perm/order-opt |12|.341589236|.569253308|**.526230**|
| D171 |12|.013283064|.638258822|**.575982**|
| **D149 negative-R2 n12** |12|**−.012314902**|.658238108|**.607541**|
| n15 split D141+H3 |15|.422840447|.721743971|**.678715**|
| n18 split D141+H3² |18|.504091658|.874234634|**.831200**|
| n18 n9phi² best overall |18|.522902975|.859365582|**.833682**|
| n21 D141+n9phi |21|.603040723|.998936099|**.943071**|
| n21 n9phi²+H3 |21|.604154186|1.011856245|**.986167**|

**This is a genuine universal-over-tested-crystals positive lower bound**: every tested crystal has Rphi≥M_b*>0; in particular D149's negative R2 (−.0123) is replaced by positive margin .6075, and D171 margin .5760 vs R2 .0133. b* is stronger than R2 on every tested crystal (margin>R2).

## 2. Cross-validation / variants

* **Full[1/7,1] fit:** β=[−.948662114,−.981935303,+2.896072326,−1.947410204], ρ=**.416840856**, margins C0 .485379,C1 .416841,D141id .551299,D141perm .526137,D171 .576113,D149 .607680,n15 .678621,n18split .831105,n18n9phi² .833682,n21D141+n9phi .942978,n21n9phi²+H3 .986166. Same picture; max violation3.4e−8 full7.
* **Excluding D149 negative-R2:** LP identical β/ρ=.416840955 — D149 is not the binding crystal; C1 n9bestRphi is bottleneck. Adding/removing D149 doesn't change optimum.
* **Support≤2 interval[1/2,1] fit:** β=[−.937438692,−.976136575,+2.878479539,−1.941040847], ρ=**.416840832**; margins all positive (.41684–.98617) on same crystals. Restricting to C≥1/2 does not improve common min because C1 levels include C .533–.969 and constraint at lower C active.
* **Per-crystal fits:** C1 individual max rho .416841 (binding); C0 .500426; D141id .553568; D171 .594891; D149 .626583; n18n9phi² .833682; etc; several other single-crystal LPs are unbounded in this finite-grid span (not needed; global fit bounded by multiple crystals).
* Cluster fit excluding D149 unchanged; no support-class split improves global min. Overfitting per crystal does not translate to a common bound; global b* is the certificate.

## 3. Naive bases (correct expectations, valid only if b≤φ)

| b(C) | margin story |
|---|---|
| R2 = −lnC | margins=R2: negative for D149 **−.012315**, D171 .013283; C0 .006291; fails positivity on negative-R2 n12. |
| 1−C | valid ≥? 1−C≤φ; margins all **negative** (−.225 to −.511); weak. |
| lnC | valid lnC≤0≤φ; margins all negative (−3.3 to −8.5). |
| C² | **INVALID** lower bound (C²=1>φ(1)=0); huge margins >4.9 misleading. |
| C, 1 | **INVALID** (at C=1 values1>φ=0); huge margins misleading. |

Thus the linear/log/quadratic lower bound b* is essential: C² alone with positive coefficient violates at C=1; b* uses negative C² coefficient and constant cancellation at C=1, with positive −lnC and negative (1−C) corrections.

## 4. Why bound works / limits

* b* is a global certificate on C∈[1/7,1] numerically: b*(C)≤φ(C); each crystal margin follows solely from EC/E[C²] and target. LP uses only known crystals; true universal positivity for all P_n would require showing M_b≥0 for all crystals/all n—not proved.
* No finite-only Θ claim; no all-n proof; b* margin lower bound .41684 is finite crystal-set LP optimum, not a universal constant. New crystals (outside known11) could in principle have negative b* margin; need test/cross-validate. But b* handles the known negative-R2 D149 where R2 failed.
* Rphi positivity for known crystals is now certified by an explicit entropy lower bound, not only computed Rphi. b* does not prove Rphi≥0 universally; it gives a candidate certificate to test/search against.
* Fixed span {1,lnC,C,C²}; richer basis (e.g. higher powers, piecewise/support-dependent) could raise margins further; support-dependent/per-crystal bounds possible but no universal proof.

## 5. Files

* `scripts/02_lp_correct.py` → `outputs/02_lp_correct.json` — recomputes EC2 by trie for base crystals, product records, LP fits all/no-negative/full7/support2, per-crystal, naive margins, coefficients, violation checks. (Earlier draft using (EC)^2 for E[C²] was discarded and not retained.)

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Computed/proposed:** explicit lower bound b*(C)=−.942052342−.978519909lnC+2.885712484C−1.943660142C²≤φ(C), with common margin **.416840955>0** across all11 known crystals incl D149 negative-R2 margin .607541; full7 fit .416840856; D149 non-binding; support2 fit .416840832; naive R2 margin negative on D149, 1−C/lnC negative everywhere, C²/C/1 invalid. **Limits:** numeric grid/float; universal all-P_n/all-n positivity not proved; finite crystal-set LP only; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
