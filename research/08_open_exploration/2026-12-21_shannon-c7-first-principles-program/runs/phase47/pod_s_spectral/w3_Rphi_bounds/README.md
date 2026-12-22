# Pod S / W3 Phase 47 — structural view of φ7(C), Rphi lower bounds/equality, search guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-210, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase47/pod_s_spectral/w3_Rphi_bounds/` only |
| status | phase-47 complete; φ7 computed/curvature analyzed; **proved R2≤Rphi pointwise (equality iff all conditionals uniform)**; φ≥−lnC, φ≥1−C; support/chord lower bounds; no universal positive Rphi bound; negative-R2 n12 witnesses still have Rphi≈.63–.66>0 |

## 0. φ7 definition / table

For a 7-symbol distribution with collision \(C=Σp_i²\), \(\phi_7(C)=\min H(p)\). Computed by support-size m=1..7 and k-vs-(m−k) two-level distributions: \(\phi(1/m)=\ln m\), φ(1)=0, nonincreasing, 0≤φ≤ln7. Sample:

| C | .142857 | .2 | .25 | 1/3 | .4 | .5 | .6 | .7 | .8 | .9 | 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| φ7(C) |1.94591|1.60944|1.38629|1.09861|.980132|.693147|.589514|.477066|.352127|.206639|0|
| −lnC |1.94591|1.60944|1.38629|1.09861|.916291|.693147|.510826|.356675|.223144|.105361|0|
| φ+lnC |0|0|0|0|.063841|0|.078689|.120391|.128983|.101278|0|

φ is **not piecewise linear**: binary case m=2, C=p²+(1−p)², φ=H₂(p) curved (approx ln2−2(C−1/2)+... near1/2). Within each support interval between consecutive 1/m points, sampling shows local concavity (negative second differences, e.g. slopes −1.076 at.6, −1.332 at.8, −1.917 at.95; binary H concave in C); at boundary points C=1/m there are cusps/vertical-tangent-like changes from the adjacent larger support, with positive second-difference spikes at~9/1998 grid points. So **not globally concave or globally convex; smooth curved pieces with cusps, not linear**.

## 1. Pointwise inequalities and R2≤Rphi

For every distribution p on7 symbols, \(H(p)≥H_2(p)≥-\ln C\) (Rényi monotonicity, \(-\lnΣp²\)). Therefore
\[
\boxed{\phi_7(C)\ge-\ln C},\qquad \phi(C)+\ln C\ge0,
\]
equality iff p is uniform on its support (C=1/m, m∈{1,...,7}). Numerically gap φ+lnC ranges [0,~.12995], vanishing exactly at C=1/7,...,1/2,1. Also \(-\ln C≥1-C\), hence \(\phi(C)≥1-C\).

Applying pointwise:
\[
R_\phi=\sum_i E\phi(C_i)-\text{target}\ \ge\ \sum_i E[-\ln C_i]-\text{target}=R_2.
\]
Thus **R2≤Rphi always**; **if Rphi≤0 then R2≤Rphi≤0**. Equality Rphi=R2 iff every conditional collision C_i∈{1,1/2,...,1/7} with conditional distribution uniform on its support a.s. (levels with C=1 deterministic are equality; nonuniform/collision interior gives strict gap). Empirical gaps Rphi−R2: n9 baseline .516431575−.006290759=.510141; n12 negative-R2 witness .658238−(−.012315)=**.670553**; n12 D171 .638259−.013283=.624976. Negative R2 does NOT force negative Rphi.

Weak collision bound: Rphi≥n−Σ_i E C_i−target; may be negative at n9 (n−7.636−1.649≈−.285), so not a positivity certificate. No lower bound Rphi≥c n proved.

## 2. Support classes s=1,2,3

For hitting-crystal/conditional support size s∈{1,2,3}: C∈[1/s,1], φ(C)∈[0,ln s].
* s=1: C=1,φ=0 (deterministic).
* s=2: C∈[1/2,1], local chord/lower \(\phi(C)≥2\ln2\,(1-C)\) (endpoints φ=.693→0).
* s=3: on[1/2,1] same chord; on[1/3,1/2], chord between (1/3,ln3),(1/2,ln2): \(\phi(C)≥\ln2+6(\ln3-\ln2)(\frac12-C)\).
These are numerical local-concavity chord bounds (validity tied to observed concavity on each piece; not rigorously proved here). They depend on EC_i/class masses; no uniform mass lower bound known. General 7-symbol C∈[1/7,1] has φ up toln7; support classes reduce max φ toln3.

## 3. Tensor additivity/equality

For product p_A⊗p_B, conditionals factor; φ and target additive: \(R_\phi(p_A⊗p_B)=R_\phi(p_A)+R_\phi(p_B)\) in any coordinate order (within-block order induces per-block Rphi sums). R2≤Rphi gap also additive; equality iff all component conditionals uniform. Products do not lower per-symbol Rphi below best factor; non-product shear/order can: n9 bestgap Rphi=.483798 < baseline K9 .516432; known n12 Rphi best .573899 <2×n6min .593695; n12 negative-R2 witness Rphi .658>.

## 4. Can shears/negative-R2 orders lower Rphi?

Yes in principle: shear changes C_i distributions/target; Rphi may fall or rise independently of R2. Known values: n6 Rphi min .296847404346; n9 best .429682791149 (at n9bestRphi plane R2=.26145, not n9bestR2); n12 best .573899143626; n12 negative-R2 witness Rphi .658238 (>positive best); n12 D171 .638259; n12 pure-phase witnesses .647/.662; Rphi order optimization in Phase45 reached .59701/.597? still > known .573899. Tensor products additive; n18/n21 may combine n12 Rphi-best with factors but no non-product lower Rphi search completed here.

Rphi=0 analysis: would imply R2≤0 and Eφ=target≥0. φ(C)=0 iff C=1 (deterministic conditional); target0 needs E[a]=0 q-a.s.; impossible for nontrivial hitting crystals? Point mass gives Rphi=0 but is not in P_n; no P_n example with Rphi=0 found; no proof it is impossible. Negative-R2 n12 witness has C_i not deterministic and Rphi positive .658, showing R2 can cross0 without Rphi crossing.

## 5. Search guidance n12/n15/n18

1. **Separate Rphi objective:** R2-minimizing edits (D171, negative double) have Rphi .638–.658, worse than known n12 Rphi best .573899. To lower Rphi, start from n9bestRphi/n12 Rphi-best crystals and optimize order/shears/φ, not from negative-R2 witness alone.
2. Order optimization for Rphi: R2/Rphi trade off; n12 order hillclimb improved Rphi to~.597 but not .5739; coordinate swaps/signs; target/Rfull invariant.
3. Shear/tensor families: n9 Rphi-best K plane and n12 Rphi-best base; extend to n15/n18/n21 via tensor/products or 3-block shears; Rphi additivity predicts products; non-product shear may lower Rphi while affecting R2.
4. Equality/gap diagnostic: compute φ(C_i)+lnC_i per level (gap Rphi−R2); levels with C near1/m uniform have zero gap; nonuniform collisions contribute. Minimizing Rphi wants large target and small Eφ; φ decreasing in C, so higher collision (more concentrated conditionals) lowers φ, but target/RJ interplay; no monotone theorem.
5. No universal lower bound Rphi≥c n; no all-n proof; Rphi positivity finite-n only.

## 6. Files

* `scripts/01_phi_analysis.py` → `outputs/01_phi_analysis.json` — φ table, slopes/curvature tests, gap φ+lnC, structural facts.
Read-only prior values cited from Phase27/28/32/45/46.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Proved:** φ(C)≥−lnC≥1−C, so Rphi≥R2; if Rphi≤0 then R2≤0; equality iff all conditional laws uniform on support; Rphi additive under tensor products. **Computed:** φ table/curvature: curved concave pieces with cusps at1/m, not piecewise linear; support s≤3 φ∈[0,ln s]; chord bounds piecewise. **Known:** n6 Rphi min .2968474,n9 .4296828,n12 .5738991; negative-R2 n12 witnesses have Rphi .638–.658>0; no Rphi≤0 found; no all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
