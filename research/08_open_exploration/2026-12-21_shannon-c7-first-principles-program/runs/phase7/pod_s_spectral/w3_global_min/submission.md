# W3 Phase-7 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-85, tree-6be26c8968d658d3). **Scope:** only `runs/phase7/pod_s_spectral/w3_global_min/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Uniform-code u1 global minimizers: rate cap and analytic TRMI floor (verified)

Let \(K\le\mathbb F_7^n\) linear, every nonzero codeword hits {3,4}; p uniform on \(H=K^\perp\) is a global minimizer at u1. Lead Alon–Füredi proof: \(P(m)=\prod_j((m\cdot g_j)^2-9)\) has degree 2n, vanishes on \(\mathbb F_7^k\setminus\{0\}\), \(P(0)\ne0\), so \(2n\ge k(7-1)=6k\), hence **k/n≤1/3**. Direct sums of span(1,2,3) tight at rate1/3 (lead ILP k=3 needs n=9).

For uniform-code minimizer:
\(n\Delta=(n-k)\ln7-n\ln\vartheta\ge n(\frac23\ln7-\ln\vartheta)\), and \(I_q=E_q[a]\ln u1+n\ln\vartheta\le n\ln\vartheta\). Therefore
\[
R\ge\frac{\frac23\ln7-\ln\vartheta}{\ln\vartheta}=0.0817265570919>1/16=0.0625.
\]
So **no uniform-code minimizer violates β≤1/16 or gives R→0**. Direct sums R=0.093411091947 constant. Rate floor for analytic R≥1/16 would require ρ≥0.345186>1/3; R→0 needs ρ→ρ*=1−lnϑ/ln7=0.383704.

**Our exhaustive RREF enumeration** (`01_hitting_codes.py`): n=3,k=1: count 8, all rate1/3, all R=.093411091947; n=3,k=2: 0. n=4,k=1: count128, best R=.25777083 (rate1/4); n=4,k=2,k=3: 0. Confirms cap and tightness.

## 2. Non-uniform u1 face sampling + sufficient entropy floor

- Hyperplane H={x0+2x1+3x2=0}: recomputed |H|=49, m=ϑ^{-3}=.02738429342, E_q[a]=.7642479631, nΔ=.2940346354, I_q=3.1477486157, **R=.0934110919470125** (matches Pod E).
- Random alternating-projection sampling of real Fourier kernel face: n=2 60 pts min R=.58015, min H/n=1.75098; n=3 40 pts min R=.70048, min H/n=1.83598. No sample below 1/16 or below hyperplane; not exhaustive; n=4 non-uniform face not searched.
- **Sufficient lemma:** at u1, \(I_q\le n\ln\vartheta\); if \(H(p)\ge(17/16)n\ln\vartheta=1.2742158n\), then \(R\ge1/16\). Hyperplane H/n=ln49/3=1.2972734>1.2742158. Not proved for all p∈ker R_n∩Δ; clean missing lemma.
- Mixtures of cosets of fixed K increase entropy and stay in same Fourier support; no lower R found. Full non-uniform face extreme-point characterization open.

## 3. s>u1 / weak TRMI(1/16)

All recorded window candidates pass: n1 min KKT .291527; n2 min .163601; n3 min .127298; p* at s=.6 .145288; non-global hyperplane KKT at .6 .116945 (<1/8, >1/16). Outside window at s=.7-.95 certified-global n2 crystals drop to .0607-.0616 (<1/16), so weak-TRMI floor must use upper window end 3/5. No new rigorous global certificate beyond K1 n2 m≥.092765173; n3 incomplete, n4 open; no known window global minimizer below 1/16.

## 4. Ratio→0 / coding-rate quantitative

Uniform linear-code class: rate≤1/3, R≥.08173>1/16, cannot R→0. To make analytic floor drop below 1/16 needs rate≥.34519; to get R→0 needs rate→.383704. Direct sums achieve only 1/3 and constant R=.093411. Higher-rate linear hitting codes impossible by Alon–Füredi; non-uniform u1 face could only beat the entropy floor by violating H≥(17/16)n lnϑ, which all samples/hyperplane satisfy. Coordinate w1: no higher-rate uniform-code route.

## 5. Files

- `scripts/01_hitting_codes.py` → `outputs/01_hitting_codes.json`
- `scripts/02_face_search.py` → `outputs/02_face_search.json`
- `scripts/03_u1_bounds_summary.py` → `outputs/03_phase7_summary.json`
- `README.md`, `submission.md`

## 6. Verdict / missing lemma

**Proved:** rate≤1/3 for linear hitting codes; analytic \(R\ge0.08172656>1/16\) for uniform-code u1 minimizers; exhaustive n=3,4 enumeration and hyperplane exact R=.093411091947. **Open:** entropy floor / R≥1/16 for non-uniform u1 face; global TRMI(1/16) on (u1,3/5] (global optimality itself open). **No ratio→0 in uniform-code class.** No finite-only C7 claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
