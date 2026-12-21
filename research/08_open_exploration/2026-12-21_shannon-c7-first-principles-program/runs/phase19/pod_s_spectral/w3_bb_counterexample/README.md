# Pod S / W3 Phase 19 — tangent quadratic/cubic inequality Q_C0 on P_n and dual separation

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-127, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase19/pod_s_spectral/w3_bb_counterexample/` only |
| status | phase-19 complete; **no Q<0 at best common C0; no R_full≤0; dual interval intersection nonempty [.40290885,.40582437]; best C0=.40488177 margin .00222476; no B&B bound implemented (sample-only)** |

## 0. Q_C0 definition / normalization

The tangent lower bound to \(R_{\rm full}=-\ln C_{\rm full}-\)target is
\[
Q_{C_0}(p)=1-\ln C_0-\frac{C_{\rm full}(p)}{C_0}-\text{target}(p),
\qquad C_{\rm full}=\frac{\sum p_xp_y^2W_{xy}^2}{m^2},\quad \text{target}=\frac{\ln(1/u_1)}m\sum p_xp_yW_{xy}a(x,y).
\]
This is the normalization that matches the stated values at H: \(Q_1\)-normalized at C0=1 is \(1-C_H-\)target \(=-0.0378842298\), and at \(C_0=C_{\rm full}(H)=.58784718\) gives \(+0.0812512111\). (Multiplying by \(m^2=\vartheta^{-2n}\), constant on P_n, gives \(m^2(1-\ln C_0)-B/C_0-m\ln(1/s)S_a\), \(B=\sum p_xp_y^2W^2\), \(S_a=\sum p_xp_yWa\); the task's displayed \((m^2/C_0)B\) term appears to be a normalization typo—sign/value cues match this formula.) For fixed p, \(Q_{C0}(p)\le R_{\rm full}(p)\), equality at \(C_0=C_{\rm full}(p)\); \(Q_{C0}\) is cubic in p.

## 1. Known-point verification, intervals and common C0

For each point, \(Q_{C0}(p)\ge0\) iff \(C_0\in I_p=[L_p,R_p]\) (two roots of \(1-\)target\(-\ln C_0-C_{\rm full}/C_0=0\)).

| point | C_full | target | R_full | interval \(I_p\) | Q at C0=C_H | Q at C0=1 |
|---|---:|---:|---:|---|---:|---:|
| H | .58784718 | .45003705 | .08125121 | [.40290885,.90558964] | **+.08125121** | **−.03788423** |
| p1 | .70973728 | .13786050 | .20499990 | [.39790691,1.45312993] | +.18607778 | +.15240222 |
| p2 | .61297352 | .22851886 | .26091468 | [.32162993,1.39295777] | +.26002642 | +.15850762 |
| p1³ | .35751384 | .41358149 | .61499971 | [.14010273,1.38983263] | +.50953197 | +.22890467 |
| p1⊗p2 | .43505016 | .36637936 | .46591458 | [.18932361,1.37252072] | +.42483533 | +.19857048 |
| uniform3 | .04782975 | .92930918 | 2.11079823 | [.01029255,1.02428529] | +.52061482 | +.02286107 |
| H×H | .34556431 | .90007409 | .16250242 | [.20530224,.64871113] | +.04336711 | −.24563840 |
| **p_outer** | .01753829 | 1.85861836 | **2.18475050** | [.00369928,.40582437] | **−.35716487** | −.87615665 |

(all R_full>0.) p_outer C_full/target computed analytically from the D6∩H6 weight enumerator (105 words: weights {0:1,2:6,3:28,4:36,5:24,6:10}).

**Common intersection** over all known points, 15 random P3 vertices and 60 random P3 mixtures:
\[
I_{\rm common}=[0.4029088457,\ 0.4058243663]
\]
(the left end is H; right end is p_outer). Inside this interval every evaluated point has \(Q_{C0}\ge0\). Maximizing the minimum Q over the evaluated set gives
\[
\boxed{C_0^\star=0.404881769889,\qquad \min Q_{C_0^\star}=0.002224761133}
\]
attained equally at H and p_outer; H×H Q at C0* = +.15059172. For P3-only samples (without p_outer/H×H), the intersection is [.40290885,.90558964] and \(C_0=C_H=.58784718\) gives min Q=.08125121 at H.

**Negative Q examples (tangent failure, not R_full failure):** at C0=1: H Q=−.03788423 (also p_outer −.87616, H×H −.24564); at C0=C_H=.58784718: p_outer Q=−.35716487. Thus no universal C0=1 or C0=C_H works across H and p_outer/H×H. **All R_full values remain positive; none ≤0** (H .08125, p_outer 2.18475, H×H .16250; random min Rfull .47428 in Phase18). No R_full counterexample/candidate.

## 2. P3 face scan for Q_C0

* 15 random P3 LP vertices (support125): at C0=C_H min Q=**.33249486**, no negative. 60 random convex mixtures: at C0=C_H min Q=**.36907345**, no negative. 7 H-coset lines: at C0=C_H min Q=.08125121 at H endpoints, interior barriers above; no negative. At C0=C0* the min over vertices/mixtures/H is .002224761 (H); no point Q<0. Interval intersection after all n3 vertices/mixtures remains [.40290885,.90558964] before adding p_outer/H×H; all their intervals contain C0*.
* Random Dirichlet/vertex scan plus coset rays found no Q<0 at C0* or C0_H. No SLSQP/projected-gradient optimization beyond random vertices/mixtures/rays; no interval branch-and-bound tree was implemented, so **no rigorous global lower bound on min_p Q_C0 nor any certificate Q≥0 on all P3**; results are sample-only.
* B&B/dual status: the interval/dual calculation above is exact per point and yields a finite-sample tangent certificate at C0* (Q≥.00222476 on the evaluated set), not a global proof. n6 products: C_full multiplicative, target additive, R_full additive; H×H is product limiting; no product sampled below. Nonproduct p_outer included; C_full for t∈(0,1) mixtures p_t not computed (sparse evaluator stores R_J/R2 not C_full); gap.

## 3. Files

* `scripts/01_scan.py` → `outputs/01_qc0_scan.json` — known intervals, 15 random vertices, 60 mixtures, coset lines, Q at C0_H.
* `scripts/02_dual_intervals.py` → `outputs/02_dual_intervals.json` — exact intervals incl. p_outer analytic, common intersection, C0*, margin.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 4. Verdict / gaps

**Proved/finite-sample:** exact per-point intervals; C0=1 fails at H (as stated); C0=C_H fails at p_outer; common C0*=0.40488177 gives Q≥.00222476 on all evaluated points (H/p_outer limiting), so no counterexample among samples; all R_full>0. **Open:** global Q_C0≥0 proof / interval B&B lower bound; SLSQP/global minimization; C_full for p_t (0<t<1) mixtures; any true R_full≤0 candidate. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
