# Pod S / W3 Phase 11 — t/Gibbs exact max atom and n=2 global target

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-101, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase11/pod_s_spectral/w3_n2_global/` only |
| status | phase-11 complete; **exact rigorous max atom \(p_x\le\vartheta^{-2}\) and entropy \(H\ge2.401648939>2\ln\vartheta\)**; weak target \((17/16)2\ln\vartheta=2.548431511\) and collision bound remain **open**, no counterexample |

## 0. One-screen answer

**t-parametrization.** \(t_x=\vartheta^2 p_x\); then \(W_{u_1}^{\otimes2}t=\mathbf1\), \(t\ge0\), \(\sum t=\vartheta^2=11.0069156990\). Since \(W_{u_1}^{\otimes2}\) has diagonal1 and nonnegative entries, \((Wt)_x=1\) gives
\[
t_x=1-\sum_{y\ne x}W_{xy}t_y\le1,
\qquad\text{hence}\qquad
\boxed{p_x\le\vartheta^{-2}=0.09085197228222658.}
\]
This is **exact algebraic**, and explains the Phase10 LP max-atom value \(0.0908519722822264\) (difference \(1.8\times10^{-16}\)). The max is attained (LP optimum).

**Exact entropy consequence.** For any probability with all atoms \(\le m=\vartheta^{-2}\), entropy is minimized by filling \(k=\lfloor1/m\rfloor=11\) atoms at m and the remainder \(r=1-km=0.0006283048955\) on one further atom:
\[
\boxed{H(p)\ge -11m\ln m-r\ln r=2.4016489393520914
\ >\ L_n=2\ln\vartheta=2.398523775160116.}
\]
Margin \(+0.0031251642\). This is now an **exact analytic** proof of the weaker entropy-gap target \(H\ge2\ln\vartheta\) for n=2 (no LP tolerance needed).

**Arithmetic / target warning.** \(2\ln\vartheta=2.398523775160116\), while
\[
(17/16)\cdot2\ln\vartheta=2.5484315111076232.
\]
The task writes both as 2.3985238. Our exact max-atom bound reaches \(2.40165>L_n\) but **not** \((17/16)L_n=2.54843151\) (short by 0.14678257). Current sampled min H=2.8465342631 exceeds both. The \((17/16)L_n\) entropy target is **not proved**.

## 1. Collision bound status (no proof, no counterexample)

Target \(\|p\|^2\le7^{-4/3}=0.0746797083678\), equivalently \(\|t\|^2\le\vartheta^4 7^{-4/3}=9.0476104567\), or \(\sum t_x^2\le9.04761\) with \(t\le1,\sum t=11.0069,Wt=1\).

* Sampled 1500 vertices: max \(\|p\|^2=0.06317315631\) (\(\|t\|^2=7.65356644\)), min H=2.8465342631; support sizes21–25 observed; best-H vertex support21; residual1.7e-15. No vertex above target.
* Phase9/10 relaxations all too weak: level-1 moment SDP .0908520, PD autocorrelation LP .09085197, top1/top2 majorization .090795, max atom .09085197; all >.0746797.
* No certified global collision/min-entropy for n2; no exact cyclotomic/algebraic value for best vertex; best vertex numerical only.
* Exact vertex criterion unchanged: support S with |S|≤25, B² characters restricted to S linearly independent (rank|S|), p_S>0 solves A_S p_S=b uniquely. Exhaustive support enumeration still not achieved (≥1500 distinct supports, ≥300 symmetry orbits in a 300 sample; Qhull 24D incomplete).

## 2. Structural observations for the remaining gap

* At a point with \(t_x=1\) (\(p_x=\vartheta^{-2}\)), the t-equation gives \(t_y=0\) for all y with \(W_{xy}>0, y\ne x\) (8 grid neighbors); the sampled best vertex does not saturate this (max weight .08443<.09085). The entropy filler bound assumes 11 atoms at the max, which is likely unattainable; proving a stronger gap requires using the linear t-equation/neighbor constraints to limit simultaneous large atoms.
* Top-1 and top-2 LP mass bounds saturate at \(M_2=2\vartheta^{-2}\) (to solver precision), so pair-mass majorization cannot improve the filler bound; higher-order t-constraints/neighbor coverage are needed.
* General n: max-atom/t-bound applies to all n (t_x≤1); n3 hyperplane attains H=2ln7=(2/3)·3ln7 and \(\|p\|^2=1/49\) exactly, so both general conjectures are sharp at n3. No n2 hyperplane code exists.

## 3. Files

* `scripts/01_exact_t_bounds.py` → `outputs/01_exact_t_bounds.json` — exact \(M_1=\vartheta^{-2}\), fill entropy, L_n and (17/16)L_n comparison, t-norm collision target and sampled values.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 4. Verdict / gaps

**Exact/proved:** \(t_x\le1\), \(p_x\le\vartheta^{-2}\) (max attained), \(H(p)\ge2.401648939>2\ln\vartheta=2.398523775\) for all p∈P2.
**Open:** \((17/16)2\ln\vartheta=2.548431511\) entropy target; collision \(\|p\|^2\le7^{-4/3}\) (\(\|t\|^2\le9.04761\)); certified n2 global extrema; exact best vertex; exhaustive support classification. **No counterexample.** No finite-only C7 claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
