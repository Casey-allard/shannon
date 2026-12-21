# Pod S / W3 Phase 8 — extreme points of the u1 face `P_n = ker R_n ∩ Δ`

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-89, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase8/pod_s_spectral/w3_extreme_face/` only |
| status | phase-8 complete; **no counterexample found to H(p)≥(2/3)n ln7 or Rényi-2 ||p||²≤7^{-2n/3}**; n=3 hyperplane attains both exactly; n=2 sampled min H=2.84653, max ||p||²=0.063173<0.074680; global n=2 extremum open |

## 0. One-screen answer

**Face:** \(P_n=\{p\ge0,\sum p=1,\hat p(\xi)=0\ \forall\xi\in B^n\setminus\{0\}\}\), \(B=\{0,\pm1,\pm2\}\). This is \(\ker R_n\cap\Delta\) at \(u_1\).

**Extreme-point characterization (exact):** \(p\) is a vertex of \(P_n\) iff its support \(S\) satisfies \(|S|\le|B|^n=5^n\), the characters of \(B^n\) restricted to \(S\) are linearly independent (rank \(|S|\)), and \(p_S>0\) is the unique solution of \(A_S p_S=b\). Equivalent: \(p\) is a minimal positive quadrature rule exact for all trig polynomials with coordinate frequencies in \(B\).

### Results table

| n | vertices / sampling | min sampled H | floor \((2/3)n\ln7\) | sampled max \(\|p\|_2^2\) | Rényi-2 target \(7^{-2n/3}\) |
|---:|---|---:|---:|---:|---:|
| 1 | all 7 distinct vertices found (random LP) | 1.52763778 | 1.29727343 | 0.23085101 | 0.273269 (=7^{-2/3}) |
| 2 | 1500 distinct vertices from random LP; >1500 vertices exist | **2.84653426** | 2.59454687 | **0.06317316** | **0.07467971** |
| 3 | 30 random vertices | 4.48258171 | 3.89182030 | (full-support random vertices ≪ target) | 0.02040816 |
| 3 | **hyperplane** H={x0+2x1+3x2=0}, support49 | **3.89182030 = 2ln7 exact** | 3.89182030 | **0.02040816 =1/49 exact** | 0.02040816 |

* **No violation found:** not a single sampled extreme point has H below the floor or ||p||² above the Rényi-2 target. At n=3 the hyperplane uniform minimizer **attains both bounds exactly** (H=2ln7, ||p||²=1/49). So Rényi-2 bound, if true, is sharp for n=3; any proof must meet equality at hyperplanes.
* **n=1 is fully sampled:** exactly 7 distinct vertices, all support5; min entropy 1.52764>1.29727; max norm² 0.23085<0.27327.
* **n=2 sampled best:** H=2.8465342631, support21, max weight0.08442986, norm²=0.06317315631 (matches lead), residual ≤1.7e-15. Gap to entropy floor: +0.25199; gap to Rényi-2 target: target−sample=0.01150655 (sample is 15.4% below target). Random LP found 1500 distinct supports in1500 solves; exhaustive vertex enumeration was not completed (many vertices).
* **n=3**: random full-support vertices H≥4.48258 (our sample; w2 random H≥4.43), well above floor3.89182. Structured products: n2best×n1best has H=4.37417, norm²=0.01458; coset mixtures of hyperplane have H=ln49+H(w)≥ln49=3.89182, norm²=(1/49)Σw_c²≤1/49 (200 Dirichlet samples max norm²0.01097, min H4.887); full uniform H=3ln7=5.83773, norm²=1/343. No nonuniform n3 mixture beat hyperplane.

## 1. What is proved / exact facts

1. **Vertex characterization** above (linear algebra / Tchakaloff): every vertex has support ≤5^n and positive weights uniquely determined; conversely such an S gives a vertex. n=1: 7 vertices, all support5.
2. **n=3 hyperplane:** p uniform on H={x0+2x1+3x2=0} is a vertex (support49=|H|), satisfies \(W_{u1}^{\otimes3}p=\vartheta^{-3}\mathbf1\), H=ln49=2ln7=(2/3)·3ln7 exactly, ||p||²=1/49=7^{-2}=7^{-2·3/3} exactly. Thus both conjectured bounds are **sharp at n=3**.
3. **n=2/n=3 structured checks:** products of P1 vertices (H=3×1.52764=4.5829 for n3; n2 product H=3.0553), coset mixtures, uniform full space, and n2best×n1best all satisfy floor and Rényi-2. No nonuniform n3 structured mixture violates.
4. **Rényi-2 is strictly stronger than entropy floor** via Rényi monotonicity H≥H2=−ln||p||². n=2 target ||p||²≤7^{-4/3}=0.0746797084; n=3 target1/49 attained by hyperplane. n=2 sampled max0.06317 is below target, so no falsification; but a proof of Rényi-2 would prove the entropy floor.

## 2. Attempted global certificate for n=2 (Rényi-2) — insufficient

LP-certified top-k mass bounds over P2:
* \(M_1=\max_i p_i=0.0908519722822264\) (exact LP optimum, symmetric).
* \(M_2=\max_{i,j}(p_i+p_j)=0.18170394456445702\) over all 48 pairs (LP; argmax pair e.g. (0,0)+(3,5)).
Using only sorted-weight constraints w1≤M1, w1+w2≤M2 and remaining weights≤w2, a majorization/fill bound gives
\(\|p\|_2^2\le0.0907952843\), which is **above** the target0.0746797084 — insufficient. Need higher-order LP/moment constraints or exhaustive vertex/branch enumeration. No certified global max ||p||² or min H for n2 was obtained. (Random/Frank-Wolfe max-norm search only reached ≤lead sampled0.063173.)

## 3. Gaps / next steps

* **n=2 exact global:** enumerate all extreme points via reverse search/double description or branch-and-bound over supports S (≤25, rank25); compute exact min H and max ||p||². Random samples give H≥2.84653, ||p||²≤0.063173, both consistent with floor/Rényi-2.
* **n=3 nonuniform:** random LP mostly full-support (support125); targeted sampling of other sparse vertices (non-code supports) still needed; hyperplane is current exact minimizer/equality case.
* **Prove** H(p)≥(2/3)n ln7 or the stronger ||p||²≤7^{-2n/3} for all p∈P_n. If a counterexample appears, compute exact rational/algebraic p, verify Fourier zeros/W^{⊗n}p=θ^{-n}1, compute H/R and test weak TRMI β=1/16: R=(H−nlnθ)/(E_q[a]lnu1+nlnθ). For a violation of Rényi-2 alone, H could still be above floor (since H≥H2), so Rényi-2 violation would not automatically refute entropy floor; an H<floor violation would.

## 4. Files

* `scripts/01_face_sampling.py` → `outputs/01_face_sampling.json` — LP sampling n1/n2/n3, vertex stats, best weights, hyperplane exact values.
* `scripts/02_renyi2_checks.py` → `outputs/02_renyi2_checks.json` — Rényi-2 targets, n2 M1/M2 LP bounds + majorization attempt, n3 structured mixtures.

Pinned runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict

Samples strongly support H(p)≥(2/3)n ln7 and stronger ||p||²≤7^{-2n/3}; n=3 hyperplane gives exact equality for both. **No counterexample found**; no proof yet. n=2 minimum/maximum not certified globally; pair-mass LP relaxation too weak. No finite-only C7 claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
