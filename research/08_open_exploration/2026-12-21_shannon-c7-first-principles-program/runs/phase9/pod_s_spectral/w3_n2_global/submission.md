# W3 Phase-9 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-93, tree-6be26c8968d658d3). **Scope:** only `runs/phase9/pod_s_spectral/w3_n2_global/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. n=2 status: no proof, no counterexample

Target: \(P_2=\{p\ge0,\sum p=1,\hat p(\xi)=0\ \forall\xi\in B^2\setminus\{0\}\}\), prove \(\|p\|^2\le7^{-4/3}=0.0746797084\) or find vertex exceeding.

- Sampled **1500 distinct LP vertices**: min **H=2.8465342631**, max **‖p‖²=0.06317315631**, support sizes21–25 observed, best-H vertex support21, max weight0.08442986, residual1.7e-15. **No vertex above target; no H below floor2.594546865.**
- Exact vertex criterion verified: support S with |S|≤25, B² characters restricted to S linearly independent (rank|S|), p_S>0 solves A_S p_S=b uniquely.
- Exhaustive enumeration not completed: Qhull halfspace intersection in 24D/49 facets was built (interior point uniform1/49 checked) but did not finish; no vertex list. No certified global max norm² min H, no exact algebraic value for best vertex. Best vertex is numerical only.

## 2. Global relaxation attempts (all too weak)

1. **Level-1 moment SDP:** y=E[p], Y=E[ppᵀ], M=[[1,yᵀ],[y,Y]]⪰0, Y≥0, diag(Y)≤y, Ay=b, AYAᵀ=bbᵀ, maximize tr(Y). SCS optimal bound **0.0908520328** ≈ max-atom bound.
2. **Positive-definite autocorrelation LP:** r=p*p̃≥0, r∈P2, \hat r=|\hat p|²≥0, r(0)=‖p‖²; maximize r(0): HiGHS optimal **0.0908519722822265** = max-atom bound.
3. **Pair-mass majorization:** M1=.0908519723, M2=.1817039446 (all48 pairs); top1/top2 fill bound .0907952843.
All >target .0746797084; none certifies n2 bound. Need higher-order SOS/Lasserre or exact branch-and-bound/support enumeration.

## 3. Structural insights / n3 comparison

- n2 dim24, rank25, vertices support≤25; large number of vertices (≥1500 sampled); support patterns21–25 observed.
- n3 hyperplane support49 has H=2ln7 and ‖p‖²=1/49=7^{-2} **exactly**, so both general conjectures are sharp at n3; any general proof meets equality at hyperplanes.
- Rényi-2 bound implies entropy floor; Rényi-2 violation alone may not violate entropy floor, but an H<floor point would; then compute R=(H−nlnϑ)/(E_q[a]lnu1+nlnϑ) and test β=1/16.
- Best sampled n2 entropy appears at support21 vertex, but global attainment/minimality not proved.

## 4. Files

- `scripts/01_n2_relaxations.py` → `outputs/01_n2_global.json`
- `README.md`, `submission.md`

## 5. Verdict / gaps

**Open:** rigorous n=2 proof of ‖p‖²≤7^{-4/3} or H≥(4/3)ln7; certified n2 global max/min; exact algebraic value and exhaustiveness of support classification. **No counterexample found.** No finite-only C7 claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
