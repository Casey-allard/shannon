# W3 Phase-8 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-89, tree-6be26c8968d658d3). **Scope:** only `runs/phase8/pod_s_spectral/w3_extreme_face/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Exact vertex characterization + sampling results

\(P_n=\{p\ge0,\sum p=1,\hat p(\xi)=0\ \forall\xi\in B^n\setminus\{0\}\}\), \(B=\{0,\pm1,\pm2\}\), is \(\ker R_n\cap\Delta\) at \(u_1\). Real LP: \(1+(5^n-1)\) equality constraints; \(\dim P_n=7^n-5^n+1\).

**Exact:** p is a vertex iff support S has |S|≤5^n, characters of B^n restricted to S are linearly independent (rank|S|), and p_S>0 solves A_S p_S=b uniquely.

| n | sampling | min sampled H | floor (2/3)n ln7 | max sampled ‖p‖₂² | Rényi-2 target 7^{-2n/3} |
|---:|---|---:|---:|---:|---:|
| 1 | all 7 distinct vertices | 1.52763778 | 1.29727343 | 0.23085101 | 0.273269 |
| 2 | 1500 distinct vertices (1500 LP solves; >1500 vertices exist) | **2.84653426** | 2.59454687 | **0.06317316** | **0.074679708** |
| 3 | 30 random vertices | 4.48258171 | 3.89182030 | — | 0.02040816 |
| 3 | **hyperplane** x0+2x1+3x2=0, support49 | **3.89182030=2ln7 exact** | 3.89182030 | **0.02040816=1/49 exact** | 0.02040816 |

n=2 best: H=2.8465342631, support21, maxw=0.08442986, ‖p‖²=0.06317315631, residual1.7e-15. Gap to floor +0.25199; sampled norm² 15.4% below target. n=3 random H≥4.48258 (w2 random ≥4.43). **No sample has H<floor or ‖p‖²>7^{-2n/3}.** At n=3 hyperplane attains both bounds exactly → sharp if true.

## 2. n=3 structured nonuniform mixtures

- Hyperplane coset mixtures: H=ln49+H(w)≥ln49; ‖p‖²=(1/49)Σw_c²≤1/49. 200 Dirichlet samples: norm² max .01097, min H4.887. Full uniform: H=3ln7=5.8377, norm²=1/343.
- Product n2best×n1best: H=4.37417>floor, norm²=.01458.
- Product of n1 extremes: H=3×1.52764=4.5829; n2 product H=3.0553.
- No structured nonuniform n3 mixture beat hyperplane.

## 3. Rényi-2 global attempt for n=2 (insufficient)

LP-certified: M1=max atom=0.0908519722822264; M2=max pair mass=0.181703944564457 over all48 pairs (argmax e.g. pair (0,0)+(3,5)). Majorization bound using w1≤M1, w1+w2≤M2, rest≤w2 gives ‖p‖²≤0.0907952843 > target0.0746797084. **Not enough**; need higher-order LP/moment constraints or exhaustive enumeration/branch. No certified global max norm²/min H for n2 obtained. Exhaustive enumeration not completed because LP found ≥1500 distinct vertices quickly.

## 4. Files

- `scripts/01_face_sampling.py` → `outputs/01_face_sampling.json` (LP sampling, vertex stats, hyperplane exact)
- `scripts/02_renyi2_checks.py` → `outputs/02_renyi2_checks.json` (targets, M1/M2 bound, n3 mixtures)
- `README.md`, `submission.md`

## 5. Verdict / gaps

**Exact:** vertex characterization; n1 all7 vertices min H1.52764; n3 hyperplane H=2ln7 and ‖p‖²=1/49 exactly (both conjectured bounds sharp at n3); n3 structured mixtures pass. **Open:** prove H≥(2/3)nln7 or stronger ‖p‖²≤7^{-2n/3} for all p∈P_n; n2 global enumeration/certificate; non-code nonuniform n3 vertices. No counterexample found. Rényi-2 violation alone would not refute entropy floor (H≥H2), only an H<floor point would; then compute R and test β=1/16. No finite-only C7 claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
