# W3 Phase-11 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-101, tree-6be26c8968d658d3). **Scope:** only `runs/phase11/pod_s_spectral/w3_n2_global/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Exact t/Gibbs max-atom result

With \(t_x=\vartheta^2p_x\), \(W^{\otimes2}t=\mathbf1\), \(t\ge0\), \(\sum t=\vartheta^2=11.0069156990\). Since W has diagonal1 and nonnegative entries, \((Wt)_x=1\) gives
\[
t_x=1-\sum_{y\ne x}W_{xy}t_y\le1 \quad\Rightarrow\quad \boxed{p_x\le\vartheta^{-2}=0.09085197228222658.}
\]
Exact algebraic, max attained; matches Phase10 LP max atom .0908519722822264 to1.8e-16.

Entropy filler bound (exact): for any probability with max atom≤m=ϑ^{-2} (k=11, r=0.0006283049):
\[
\boxed{H(p)\ge -11m\ln m-r\ln r=2.4016489393520914\ >\ L_n=2\ln\vartheta=2.398523775160116.}
\]
This is an exact analytic proof of the weaker entropy-gap target H≥2lnϑ for n=2, margin +0.0031251642.

**Arithmetic warning:** \(2\ln\vartheta=2.398523775160116\), while \((17/16)\cdot2\ln\vartheta=2.5484315111076232\). Task text equates both to2.3985238. Our bound proves the former, **not** the latter (short by .14678257). Sampled minH=2.8465342631 exceeds both.

## 2. Collision target: still open, no counterexample

Target \(\|p\|^2\le7^{-4/3}=0.0746797084\) ⇔ \(\|t\|^2\le\vartheta^4 7^{-4/3}=9.0476104567\).

- Sampled 1500 vertices: max ‖p‖²=.06317315631 (‖t‖²=7.65356644), min H=2.8465342631, supports21–25, best-H support21, residual1.7e-15. No vertex above target.
- Prior relaxations all ~.0908: level1 SDP .0908520, PD autocorr LP .09085197, top1/top2 majorization .090795, max atom .09085197; too weak.
- No certified global collision/min entropy; no exact cyclotomic/algebraic value of best vertex; best vertex numerical only.

## 3. t/Gibbs structure and enumeration status

- If \(t_x=1\), t-equation forces \(t_y=0\) on the 8 W-neighbors y≠x; sampled best vertex max weight .08443<.09085 so does not saturate. Filler bound assumes 11 atoms at max, likely unattainable; stronger gap requires neighbor/t-constraints.
- Top1/top2 LP masses saturate at M2=2ϑ^{-2}; pair majorization cannot improve filler bound; need higher-order t-constraints/coverage.
- Exact vertex criterion: support S≤25, B² characters restricted to S independent rank|S|, p_S solves A_S p_S=b uniquely. ≥1500 distinct supports sampled; 300-vertex sample had ≥300 symmetry orbits under the392-element group; exhaustive count/classification still open (Qhull24D incomplete).
- n3 hyperplane attains H=2ln7 and ‖p‖²=1/49 exactly (both general bounds sharp at n3); no n2 hyperplane code.

## 4. Files

- `scripts/01_exact_t_bounds.py` → `outputs/01_exact_t_bounds.json`
- `README.md`, `submission.md`

## 5. Verdict / gaps

**Exact/proved:** \(t_x\le1\), \(p_x\le\vartheta^{-2}\) (attained), \(H(p)\ge2.401648939>2\ln\vartheta=2.398523775\) for all p∈P2.
**Open:** \((17/16)2\ln\vartheta=2.548431511\) entropy target; collision \(\|p\|^2\le7^{-4/3}\) (\(\|t\|^2\le9.04761\)); certified n2 extrema; exact best vertex; exhaustive support count/classification. **No counterexample.** No finite-only C7 claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
