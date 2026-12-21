# W3 Phase-2 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-61, tree-6be26c8968d658d3). **Scope:** only `runs/phase2/pod_s_spectral/w3_nonconic_invariants/`. No git, no `__pycache__`, no writes outside scope; pinned Python used. **Verdict:** no surviving nonconic locally defined bound with an exponential absolute deficit on C7^n; corridor unchanged.

## 1. Exact subgraph hierarchy (ESH)

**Definition implemented:** theta SDP plus exact-subgraph constraints \(X[W]\in\mathrm{STAB}^2(G[W])=\mathrm{conv}\{ss^T:s\text{ stable set of }G[W]\}\) for every \(|W|=k\), levels \(k=3,4,5\) (Gaar ESH definition). Aut-invariant parameterization on \(C_p^{\boxtimes d}\): one diagonal variable plus one variable per ordered-pair difference orbit; exact affine-hull/facet representation of each used induced-subgraph squared stable-set polytope. Aut-orbit reps: C5 k3/4/5 = 2/1/1; C7 = 4/4/3; C7² = 63/627/5061.

Values (CLARABEL; exact α from prior HiGHS):

| graph | α | θ | ESH k=3 | ESH k=4 | ESH k=5 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| \(C_5\) | 2 | 2.23606798 | **2.000000003** | **2.000000020** | **2.000000043** |
| \(C_7\) | 3 | 3.31766721 | **3.000000009** | **3.000000005** | **2.999999999** |
| \(C_7^2\) | 10 | 11.0069157 | **11.006915728** | **11.006915716** | not completed in timebox (had 5061 orbits; facet processing stopped at wrap-up) |

C7² comparisons: exact α=10; \(\rho_2\) (plain=signed) certified \([10.006281876,10.014761949]\); θ²=11.006915699. Thus ESH k=3 already exact α on C5,C7, but on C7² both k=3 and k=4 equal theta² exactly — no improvement at the second power, no exponential deficit; fixed-level ESH closure appears theta-tight. Inequality counts on C7²: k3 164 deduped, k4 2377; statuses k3 optimal, k4 optimal_inaccurate.

## 2. Cvetković inertia / shifted spectral bound

\(A_{C_7^n}+I=(A_{C_7}+I)^{\otimes n}\), eigenvalues of \(A_{C_7}+I\): \(v_0=3\) (mult1), \(v_1,v_2,v_3\) roots of \(x^3-2x^2-x+1=0\) (each mult2), with exact field arithmetic \(v_1v_2v_3=-1\), \(v_2=v_1^2-2v_1\), \(v_3=2+v_1-v_1^2\). Exact eigen-sign counts and Cvetković bound \(B_n=n_0+\min(n_+,n_-)\):

| n | n+ | n- | n0 | B_n | B_n^{1/n} | B_n/θ^n |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 4 | 0 | 3 | 3.000000 | 0.9042 |
| 2 | 21 | 28 | 0 | 21 | 4.582576 | 1.9079 |
| 3 | 117 | 226 | 0 | 117 | 4.890973 | 3.204 |
| 4 | 825 | 1576 | 0 | 825 | 5.359367 | 6.8096 |
| 5 | 5853 | 10954 | 0 | 5853 | 5.668599 | 14.5618 |
| 6 | 40005 | 71884 | 5760 | 45765 | 5.980749 | 34.3192 |
| 12 | 5372959497 | 8326401304 | 141926400 | 5514885897 | 6.483279 | 3101.29 |
| 30 | 10142609445741690019216965 | 12390770507530816509642124 | 5960337419751559004160 | 10148569783161441578221125 | 6.816271 | 2.40669e9 |

Exact zero counts at n=6,12,30 (e.g. n0(6)=5760 from \(P=(v_1v_2v_3)^2=1\)). \(B_2=21>\vartheta^2=11.0069\); roots →7; dead. \(\min_{c\ne0}n_+(I+cA_n)=B_n\) exactly (threshold argument). Calibration: Cvetković C5=2=α, C7=3=α, C7bar=3>α=2 (loose), G27 SRG spectrum \(10^1,1^{20},(-5)^6\): n+=21,n-=6 → bound 6=α(G27)≤7 (positive control). Record's variable-matrix \(\pi_+\) already closed/nonmultiplicative: \(\pi_+(C5)=2<\sqrt5\), \(\pi_+(C5^2)\ge5>4=\pi_+(C5)^2\) (sign flip).

## 3. Other spectral/cut bounds

* Schrijver \(\theta'=\theta+X_{ij}\ge0\): computed \(\theta'(C5)=2.236067978\), \(\theta'(C7)=3.317667201\), \(\theta'(\overline{C7})=2.109916312\), \(\theta'(C7^2)=11.0069274\approx\theta(C7^2)=11.0069308\); theta-tight, no gain. ESH k=3 (includes X≥0 and all triple exactness) already equals theta².
* Fractional clique cover of \(C_7^n\) = \(7^n/\omega= (7/2)^n\) exactly, root 3.5>theta; useless.
* Prior closures: fractional Haemers and anisotropic orthogonal rank closure \(=7/2\); PSD box \(\Phi_{\rm box}(C7^4)\le147\) root3.482>theta, R open; Schatten \(G_p\ge3.512\); all ≥theta or open with no sub-theta all-n bound.

## 4. Files / commands

Under `runs/phase2/pod_s_spectral/w3_nonconic_invariants/`:
* `scripts/eshlib.py`, `scripts/01_esh_results.py`, `scripts/02_inertia_bounds.py`, `scripts/03_other_bounds.py`.
* `outputs/01_esh_results.json`, `outputs/02_inertia_bounds.json`, `outputs/03_other_bounds.json`, plus orbit caches `outputs/esh_orbits_*` and probe ESH JSONs.

All commands use `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

## 5. Verdict / missing lemma

No surviving nonconic locally defined monotone bound gives \(\rho(C_7^n)\le(c\theta)^n\) for some \(c<1\) all large n. ESH k=3,4 collapse to theta² on C7² (despite being exact α on C5,C7 at n=1); inertia grows to rate7; theta', fractional clique cover and rank closures are theta-tight or above. Missing lemma/falsifier: exhibit a locally defined hierarchy whose asymptotic relative gap does not vanish (exponential absolute deficit), or prove that all such fixed-level/local hierarchies are theta-tight. Corridor unchanged: \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
