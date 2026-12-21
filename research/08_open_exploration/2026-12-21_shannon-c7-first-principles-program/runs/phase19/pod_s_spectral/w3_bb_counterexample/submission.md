# W3 Phase-19 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-127, tree-6be26c8968d658d3). **Scope:** only `runs/phase19/pod_s_spectral/w3_bb_counterexample/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used. No B&B tree implemented — results sample-only.

## Q_C0 normalization and known points

Normalized tangent \(Q(C0)=1-\ln C0-C_{\rm full}/C0-\text{target}\) (multiplying by m²=θ^{-2n} gives the p-form; this is the normalization matching stated H values). At H: Q(1)=**−0.03788423**, Q(C_H=.58784718)=**+.08125121**. Per-point nonnegative interval \(I_p=[L_p,R_p]\):

| point | C_full | target | R_full | interval | Q(C0=C_H) | Q(1) |
|---|---:|---:|---:|---|---:|---:|
| H | .58784718 | .45003705 | .08125121 | [.40290885,.90558964] | +.08125121 | −.03788423 |
| p1 | .70973728 | .13786050 | .20499990 | [.39790691,1.45312993] | +.18607778 | +.15240222 |
| p2 | .61297352 | .22851886 | .26091468 | [.32162993,1.39295777] | +.26002642 | +.15850762 |
| p1³ | .35751384 | .41358149 | .61499971 | [.14010273,1.38983263] | +.50953197 | +.22890467 |
| p1⊗p2 | .43505016 | .36637936 | .46591458 | [.18932361,1.37252072] | +.42483533 | +.19857048 |
| uniform3 | .04782975 | .92930918 | 2.11079823 | [.01029255,1.02428529] | +.52061482 | +.02286107 |
| H×H | .34556431 | .90007409 | .16250242 | [.20530224,.64871113] | +.04336711 | −.24563840 |
| **p_outer** | .01753829 | 1.85861836 | **2.18475050** | [.00369928,.40582437] | **−.35716487** | −.87615665 |

p_outer C_full/target analytic from D6∩H6 weight enumerator (105 words; weights 0:1,2:6,3:28,4:36,5:24,6:10). All R_full>0.

## Dual intervals / common C0

Intersection over all known points +15 random P3 vertices+60 mixtures:
\[
I_{\rm common}=[0.4029088457,\ 0.4058243663]
\]
(left end H, right end p_outer). Best maximin over evaluated points:
\[
\boxed{C_0^\star=0.404881769889,\quad \min Q_{C_0^\star}=0.002224761133}
\]
attained at H and p_outer equally; H×H Q(C0*)=+.15059172. P3-only intersection is [.40290885,.90558964], C0=C_H gives minQ=.08125121 at H.

Negative Q examples (tangent failure, not R_full failure): C0=1 fails at H; C0=C_H fails at p_outer Q=−.35716487; C0=1 also p_outer −.87616 and H×H −.24564. No universal C0=1/C_H; all R_full remain positive, no R_full≤0 or w5 candidate.

## P3 scan

- 15 random P3 LP vertices: at C0=C_H min Q=**.33249486**, none negative.
- 60 random convex mixtures: at C0=C_H min Q=**.36907345**, none negative.
- 7 H-coset lines: at C0=C_H min=.08125121 at H endpoints, barriers above; none negative.
- At C0* min over all evaluated=.002224761 (H); no Q<0. All vertex/mixture intervals contain C0*.
- No SLSQP/projected-gradient optimization beyond random vertices/mixtures/rays; no interval B&B tree; **no rigorous global lower bound on min Q_C0 and no proof Q≥0 on all P3** — finite-sample certificate only. n6 products: C_full multiplicative, target/R_full additive; H×H limiting; no product below. C_full for p_t (0<t<1) mixtures not computed (gap).

## Files

- `scripts/01_scan.py` → `outputs/01_qc0_scan.json`
- `scripts/02_dual_intervals.py` → `outputs/02_dual_intervals.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Finite-sample exact:** intervals, common C0*=0.40488177, margin .00222476; C0=1 fails H as expected; C0=C_H fails p_outer; no Q<0 at C0* on samples; no R_full≤0. **Open:** global B&B lower bound/proof Q_C0≥0; SLSQP/global minimization; C_full for p_t mixtures; any true R_full counterexample. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
