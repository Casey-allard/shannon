# Pod S / W3 Phase 32 — sharp 3-moment Gaussian envelope G3 on Y∈[0,ln3]; baseline certification

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-165, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase32/pod_s_spectral/w3_3moment_theory/` only |
| status | phase-32 complete; **G3 two-point Gaussian envelope derived; at baseline ΣG3=.027085087 gives R_J+ΣG3=.006262517>0, certifying c3=.000695835 (<actual c0=.000698973); 2-atom level equality, 3-atom levels tiny slack; no general all-n proof** |

## 0. Setup

Y_i=−ln C_i∈[0,L3], L3=ln3=1.098612288668; f(y)=e^{-y}; g_i=E[Y_i]+ln E[e^{-Y_i}]. Identity \(R_2=R_J+\sum_i g_i\). Baseline n9 K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]; C_min=.530629349>1/3 (so Y≤ln3 valid); R2=.006290758767,RJ=−.020822570100.

## 1. Moment-space / dual theory for G3

\(G3(μ,m2,m3)=μ+\ln\min\{E e^{-Y}: E\{1,Y,Y²,Y³\}=(1,μ,m2,m3),\ Y∈[0,L3]\}\). Normalize central moments: v=m2−μ², k3=central third, γ=k3/v^{3/2}.

**Extended Chebyshev system:** \(\{1,y,y²,y³,e^{-y}\}\) has Wronskian
\[
W(y)=12e^{-y}>0,
\]
so it is an extended T-system; \(f^{(4)}(y)=e^{-y}>0\) (f is 4-convex).

**Dual cubic q≤f:** At an optimum the dual cubic q(y)=α0+α1y+α2y²+α3y³ satisfies q≤e^{-y}, touches at support contact points; interior contacts are double (q=f,q'=f'), endpoints simple.

**Generic extremal two-point (Gaussian) law:** if the two-point law with the given first3 moments has nodes inside[0,L3], it is optimal. Solve
\[
\gamma=\frac{1-2p}{\sqrt{p(1-p)}}\quad\Longleftrightarrow\quad p=\frac{1-\gamma/\sqrt{\gamma^2+4}}2,
\]
where p is weight at upper node b. Let \(d=\sqrt{v/(p(1-p))}\), \(a=μ-pd,\ b=μ+(1-p)d\). If \(0≤a<b≤L3\),
\[
\boxed{G3(μ,v,γ)=μ+\ln[(1-p)e^{-a}+p e^{-b}]}.
\]
Contact certificate: q is the cubic Hermite interpolant to f at a,b (q(a)=f(a),q'(a)=f'(a),q(b)=f(b),q'(b)=f'(b)). Since f^{(4)}>0, the Hermite error gives
\[
f(y)-q(y)=\frac{f^{(4)}(\xi)}{4!}(y-a)^2(y-b)^2=\frac{e^{-\xi}}{24}(y-a)^2(y-b)^2\ge0\quad(y∈[0,L3]).
\]
q matches the first three moments of the two-point law, so \(E_\nu[e^{-Y}]≥E_{\rm two-point}[e^{-Y}]\), proving G3 is a rigorous lower bound given those moments. If nodes lie outside[0,L3], boundary principal representations (Radau/Lobatto: one endpoint simple + interior double, or two endpoints etc.) apply; not needed at baseline. If v=0, G3=0.

**Equality conditions:** G3=g_actual iff the actual Y law is supported on the two nodes {a,b} with weights {1−p,p}. Any 2-atom law satisfying the moment constraint is reproduced exactly by G3 (three moments determine two-node law); a nondegenerate 3-atom law has first3 moments matching the Gaussian 2-point law but different higher moments, so strict slack occurs unless all three atoms collapse onto {a,b}. Thus levels with 2 atoms have zero loss; 3-atom levels small positive loss.

## 2. Baseline per-level G3 values (moments from w1_Yidist)

| i | μ | v | central m3 | skew γ | p(b) | a | b | g actual | G3 | loss g−G3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1|.430449407|0|0|—|—|—|—|0|0|0|
|2|.201015804|.004798711|+.0004806954|1.446049|.207041106|.165618901|.336584481|.002319436706|**.002319436706**|≈1.4e−16|
|3|.510114941|.029922283|−.0129275697|−2.497611|.890288678|.017353106|.570838562|.017281463891|**.017264762491**|1.67014e−5|
|4|.200706920|.001457489|+.0000123135|.221295|.445011792|.166521058|.243341184|.000726528389|**.000726520848**|7.540e−9|
|5|0|0|0|—|—|—|—|≈0|0|≈0|
|6|.313551502|.012613254|−.0027448991|−1.937696|.847915774|.048367182|.361115603|.006785899881|**.006774367227**|1.15327e−5|
|7–9|0|0|0|—|—|—|—|0|0|0|

All nodes a,b lie inside [0,ln3] (max b=.57084<1.09861). Hermite lower-bound check on dense grid: max(q−f)≤0 (numeric max violation0.0). Cubic contact certificate therefore applies at every nondegenerate level.

**Sums:**
\[
\sum g_i= \mathbf{.027113328867},\qquad \sum G3_i=\mathbf{.027085087272},\qquad \text{loss}=\mathbf{.000028241595}\quad(0.104\%\text{ of gap}).
\]
Level2 is 2-atom exact; levels4/6 are 3-atom with tiny slack; level3 3-atom slack1.670e−5; total slack dominated level3 and6. G3 captures99.896% of actual sumg.

**Certification at baseline:**
\[
R_J+\sum_i G3_i=-.020822570100+.027085087272=\mathbf{+.006262517172>0}.
\]
Thus the 3-moment bound certifies a **positive** lower bound \(R_2≥.006262517172\), i.e.
\[
c_3=(R_J+\sum G3)/9=\mathbf{.000695835241}\quad\text{per level}
\]
(vs actual c0=R2/9=.000698973196: G3 certifies 99.55% of actual c0; residual slack .0000282416). This is a per-level analytic/Hermite certificate given the baseline moments and node feasibility; all arithmetic float64, not yet enclosed in rational intervals.

## 3. Atomic / support envelope and tighter supports

* G2 (mean,var only) with support [0,ln7]: ΣG2=.015618537, RJ+ΣG2=−.005204033 (fails).
* With tighter universal support C∈[1/3,1] (Y≤ln3): ΣG2=.019878463, RJ+ΣG2=**−.000944107** (still fails).
* With baseline-observed support C≥C_min=.530629349 (Y≤Lmax=.633691526): ΣG2=.023962102, RJ+ΣG2=**+.003139532>0** (passes; c2=.000348837). This uses baseline-specific atomic information.
* Atomic envelope: if the exact atomic C values are known (as baseline distributions), the exact per-level gaps are g_i and Σg_i=R2−RJ=.027113329; that is the sharpest atomic bound and recovers actual R2 exactly. It is data-specific, not a general certificate across crystals. Tighter C_min does not change G3 if Gaussian nodes remain inside[0,Lmax] (they do: all b≤.57084<Lmax=.63369), so G3=.027085087 is unchanged; support only improves G2.
* Higher support/c_min knowledge can rule out the extremal mass at 1/3 if actual C_min>.333; it raises G2 substantially (.01988→.02396) but remains weaker than G3 (.02709).

## 4. All-n / general-crystal obstruction

* A general proof of \(\sum_i G3_i≥−R_J+c n\) would need uniform control of per-level moments (μ_i,v_i,γ_i), node feasibility inside[0,ln3], and a relation between these and R_J. None is proved. Baseline passes with c3=.000695835, but this is a single n9 crystal; c0=R2/9 is empirical, not a universal constant.
* G3 is not jointly convex in moments (same nonconvexity issue as G2); no simple averaging/Jensen argument. For some moment triples relevant to other crystals/levels, Gaussian nodes may exit[0,L3], requiring boundary principal representations; formulas change and lower bounds are weaker; no classification across all K/crystals/n.
* 3-atom levels have strict slack; level3/6 losses .00002824 total at baseline. 4-moment/Hermite quartic or exact atomic constraints would remove this slack (recovering actual sumg and c0=.000698973), but again is distribution/crystal-specific. All-n proof remains open; no finite-only Θ claim.
* R2≤R_phi; any R2 certificate also bounds R_phi; baseline R_phi=.516432 positive. Rate1/3 tight for linear hitting K; no all-n argument.

## 5. Files

* `scripts/01_g3.py` → `outputs/01_g3.json` — G3 formulas/nodes/weights, per-level g/G3/loss, Hermite grid check, sums/RJ+certified c3, G2 support comparisons.
Read-only input: Phase31 w1_Yidist summary moments.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Proved/verified:** extended T-system Wronskian12e−y; Gaussian two-point min-moment law with cubic Hermite contact certificate q≤f; equality iff actual law is two-atom on nodes; 2-atom level2 exact, 3-atom levels3/4/6 tiny slack. **Baseline:** ΣG3=.027085087272; RJ+ΣG3=.006262517172>0; c3=.000695835241; actual c0=.000698973196; loss .000028241595; Hermite check passes. **Support:** G2 fails at L3 (RJ+ΣG2=−.000944107) but passes with observed C_min (.003139532). **Open:** general all-n/crystal proof of ΣG3≥−RJ+cn; node feasibility/boundary cases; rational-interval moment enclosure; no finite-only Θ claim.
