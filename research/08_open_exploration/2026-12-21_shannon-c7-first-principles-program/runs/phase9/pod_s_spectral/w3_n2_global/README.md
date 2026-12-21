# Pod S / W3 Phase 9 — rigorous n=2 global bound attempt for `P_2`

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-93, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase9/pod_s_spectral/w3_n2_global/` only |
| status | phase-9 complete; **no proof and no counterexample for n=2**; sampled min H=2.846534, max ||p||²=0.06317316<target0.07467971; all attempted LP/SDP relaxations too weak (≈0.0908) |

## 0. One-screen answer

**Target:** for \(P_2=\{p\ge0,\sum p=1,\hat p(\xi)=0\ \forall\xi\in B^2\setminus\{0\}\}\), \(B=\{0,\pm1,\pm2\}\), prove \(\|p\|_2^2\le7^{-4/3}=0.0746797084\) (stronger Rényi-2 bound; implies \(H\ge\frac43\ln7=2.594546865\)) or find a vertex violating it.

**Result:** no counterexample found; no rigorous global bound proved.

* Sampled 1500 distinct LP vertices (1500 random-objective HiGHS solves): min \(H=\mathbf{2.8465342631}\), max \(\|p\|^2=\mathbf{0.06317315631}\), support sizes21–25 observed, best-H vertex support21, max weight0.08442986, residual ≤1.7e-15. Sample is 15.4% below Rényi-2 target; no vertex above target.
* **Exact vertex characterization (restated/verified):** p is a vertex iff support S has |S|≤25, the B² characters restricted to S are linearly independent (rank|S|), and \(p_S>0\) solves \(A_S p_S=b\) uniquely.
* **New global-bound attempts (all fail, recorded):**
  1. **Level-1 moment SDP** on p variables (y=E[p], Y=E[pp^T], M=[[1,yᵀ],[y,Y]]⪰0, Y≥0, diagY≤y, Ay=b, AYAᵀ=bbᵀ, maximize trY): SCS optimal bound **0.0908520328**, essentially max-atom bound; not enough.
  2. **Positive-definite autocorrelation LP:** for p∈P2, \(r=p*\tilde p\ge0\), \(r∈P2\), \(\hat r=|\hat p|^2\ge0\), \(r(0)=\|p\|^2\); maximize r(0) over r∈P2, r≥0, r symmetric, \hat r≥0: HiGHS optimal **0.0908519722822265**, equal to the max-atom LP bound; not enough.
  3. **Pair-mass majorization:** M1=0.0908519723, M2=0.1817039446 over all48 pairs; top1/top2 fill bound gives 0.0907952843; not enough.
* **Exhaustive enumeration attempt:** transformed P2 to 24 variables with 49 inequalities; started `scipy.spatial.HalfspaceIntersection` (Qhull) with interior point uniform1/49. It did not complete in the available window (no vertex list produced); therefore **no certified global max norm² or min H for n2**, and no exact algebraic value for the best vertex. The best vertex is only numerical; exact cyclotomic-field reconstruction not performed.

## 1. Structural facts / n=3 comparison

* n=2: P2 dim24, rank25 equality constraints; vertices have support≤25. Random LP finds many vertices (≥1500 distinct supports in1500 solves); known support sizes21–25.
* n=3 hyperplane \(H=\{x_0+2x_1+3x_2=0\}\) has support49, H=2ln7=(2/3)·3ln7 exactly and ∥p∥²=1/49=7^{-2}=7^{-2·3/3} exactly (Phase8). So the conjectured general bounds are sharp at n=3; a general proof must meet equality at hyperplanes.
* n=2 sampled min H2.84653 > floor2.59455; max norm .063173 < target .074680. The best-H vertex has support21; whether it is the global entropy minimizer (and whether support21 is minimal) is **not certified**.
* Rényi-2 bound would imply entropy floor (H≥H2), so it is a stronger target. A violation of Rényi-2 alone would not automatically violate entropy floor; an H<floor point would. For such a point compute \(R=(H-n\ln\vartheta)/(E_q[a]\ln u_1+n\ln\vartheta)\) and test β=1/16.

## 2. What was attempted for exact n=2 global certification

* **LP support enumeration:** vertex criterion exact, but number of vertices is large (≥1500 sampled quickly); exhaustive enumeration by bases/supports not completed.
* **Qhull halfspace intersection:** H-representation in 24D with49 facets built and interior point checked (slacks negative); Qhull run killed after >1min without output. This is a numerical route; even completion would need exact/interval verification of the vertex list.
* **Relaxations:** moment SDP and PD-autocorrelation LP both attain ≈max atom0.090852; pair majorization0.090795; all >target0.07468. Need stronger constraints (e.g. higher-order Lasserre/SOS on 24 variables, or exact branch-and-bound over supports) — not achieved.

## 3. Files

* `scripts/01_n2_relaxations.py` → `outputs/01_n2_global.json` — sampled best (Phase8), target values, three relaxation bounds, exact-global status.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 4. Verdict / gaps

**Open:** rigorous n=2 proof of \(\|p\|^2\le7^{-4/3}\) (or \(H\ge\frac43\ln7\)); certified global max norm²/min H; exact algebraic value of sampled best vertex; exhaustive vertex count/support classification. **No counterexample found.** All sampled vertices and structured n3 checks satisfy both conjectured bounds; n3 hyperplane gives equality for both. No finite-only C7 claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
