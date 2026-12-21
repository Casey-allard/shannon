# W3 phase-1 submission to lead `c7-pod-s`

**Worker:** `c7-s-w3` (task-55, tree-6be26c8968d658d3). **Scope:** only `runs/phase1/pod_s_spectral/w3_asymptotics_theta/`. **Status:** phase-1 complete. No corridor movement; no `__pycache__`, no git, no writes outside scope.

## 1. Definition, identities, calibrations

\(\rho_2(G)\): independent subsets \(|S|\le2\) basis; independent \(U\), \(|U|\le4\), moments \(\mu_U\); \(M_{S,T}=\mu_{S\cup T}\) (0 on non-independent union); \(M\succeq0\); \(\rho_2=\max\sum_v\mu_{\{v\}}\).

**Plain \(\rho_2\) = Stage-41 `Las_2^signed`:** for every basis row \(S\) with \(|S|\le2\), \(M_{S,S}=\mu_S\), so PSD already forces \(\mu_S\ge0\) for \(|S|\le2\). Stage-41 `signed` adds exactly these redundant inequalities; `Las_2^+` additionally imposes \(\mu_{3,4}\ge0\) and is slightly tighter. Also \(\alpha(G)\le\rho_2(G)\le\vartheta(G)\) (level-2 subset of level-1/theta body).

Independent calibration (HiGHS exact alpha + CVXPY dense SDP):
* \(\rho_2(C_5)=2=\alpha(C_5)<\sqrt5=\vartheta(C_5)\).
* \(\rho_2(C_7)=3=\alpha(C_7)<\vartheta(C_7)=3.3176672074\).
* \(\rho_2(\overline{C_7})=2=\alpha(\overline{C_7})\); \(\rho_2(P_n)=\alpha(P_n)=\lceil n/2\rceil\) for \(n=2..7\); \(\rho_2=\alpha\) on \(C_4,C_6,K_1,K_2,K_3,\overline{K_2},\overline{K_3}\).
* \(\rho_2(C_5^2)=5=\alpha=\vartheta(C_5)^2\) (dense and symmetry-reduced; plain value 5.00000000265).

## 2. C7² result (task 2)

Exact \(\alpha(C_7^2)=10\), recomputed by HiGHS MILP; one verified maximum code in vertex indexing \((x,y)\mapsto7x+y\) is \(\{0,2,12,15,17,26,29,31,41,46\}\).

**Certified bracket for \(\rho_2(C_7^2)\) (plain = signed):**
\[
10.006281876191439\le \rho_2(C_7^2)\le 10.014761948714701,
\]
Stage-41 certified strict-PD primal LB / CLARABEL certified dual UB; raw CLARABEL value 10.0128. `Las_2^+` bracket is \([10.001019582,10.010978898]\).

Our independent symmetry implementation: 49 vertices, basis 1030, 237 G-orbit moments (Aut order 392), 21 Fourier free basis orbits, 10 realified blocks (one 44×44 + nine 42×42; construction asymmetry ≤1.4e-14). Dense/symmetry checks agree on C5, C7, C5². Direct C7² attempts: CLARABEL hit a numerical `SolverError`; capped SCS (20000 iters) returned 10.014671661832235 with status `optimal_inaccurate`, inside the certified Stage-41 bracket and within \(9\times10^{-5}\) of its upper end (not used as a certified value). Authoritative C7² numbers are the Stage-41 certified bracket.

Comparisons: \(\alpha=10\); \(\vartheta(C_7)^2=11.006915699\); VSC(C7²)=10.936722 (record); Bucket-27 3-point Terwilliger \(\vartheta_3(C_7^2)=10.259283\). Thus level-2 Lasserre is strictly tighter than 3-point Terwilliger at \(n=2\) and far below theta².

C7³ was not recomputed (symmetry dimension too large here; Stage-41 data used): `Las_2^signed` \(C_7^3\in[34.052169405,34.113846976]\), `Las_2^+` \(\in[33.968681306,34.029026734]\); exact \(\alpha(C_7^3)=33\) (recorded).

## 3. Supermultiplicative sequence and asymptotics (tasks 3–4)

\(\rho_2\) is **supermultiplicative** (lead proof; Stage-41 proof for signed/plus via product pseudo-moments). Hence \(a_n=\rho_2(C_7^n)^{1/n}\) is nondecreasing. Since \(\rho_2\le\vartheta\), \(a_n\le\vartheta(C_7)\); so \(L=\lim_n a_n=\sup_n a_n=\liminf_n\rho_2(C_7^n)^{1/n}\) exists.

Certified `signed` (=plain) root intervals:
\[
a_1=3;\quad a_2\in[3.163270756,3.164610868];\quad
a_3\in[3.241267902,3.243223655];\quad
a_4\in[3.274401942,3.286800089].
\]
Midpoint ratios \(a_n/\vartheta\): \(0.904250,0.953664,0.977267,0.988828\); deficits \(\vartheta-a_n\): \(0.317667,0.153726,0.075421,0.037066\) (ratios \(0.484,0.491,0.491\)). `Las_2^+` (tighter) midpoints: \(3,3.163226,3.239575,3.278283\), ratios \(0.90425\to0.95345\to0.97646\to0.98813\); Aitken \(\Delta^2\) on last three gives \(3.318089=\vartheta+4.2\times10^{-4}\); log-deficit geometric fit has ratio \(0.4993\) per level.

**Record reconciliation.**
* Stage-41 `A41-4`: fixed-level `Las_2` retired as a \(\Theta(C_7)\) engine; `Las_2^+` \(n=4\) lower floor \(114.630444^{1/4}=3.272088>\mathrm{C23}\); normalized `Las_2^+`/\(\vartheta^n\) climbs \(0.9043\to0.9093\to0.9319\to0.9606\) for \(n=1..4\). No recorded theorem proves \(L_\infty^+=\vartheta\); it is an open ceiling statement, but the trend favors it.
* **Bucket 27** (`MASTER_OBSTRUCTION_MAP_2026-12-20.md:46`) proves for the fixed-level **Terwilliger / k-point** hierarchy \(\vartheta_k\): \(\vartheta_k(C_7^{\boxtimes d})/\vartheta^d\ge1-O(k(3/7)^d)\to1\), hence \(\lim_d\vartheta_k^{1/d}=\vartheta\), via conditioning on \(k-1\) vertices. **Scope check:** the displayed instantiation is 3-point Terwilliger \(\vartheta_3\) (\(\vartheta_3(C_7^2)=10.259283>\rho_2(C_7^2)\approx10.01\)); as stated this lower-bounds the weaker Terwilliger relaxation and does **not** automatically lower-bound the stronger level-2 Lasserre \(\rho_2\). Extending it to \(\rho_2\) needs an extra conditioning lift (e.g. \(\rho_2(G)\ge\vartheta(G-N[v])\)), which we did not verify. So no proof that \(L=\vartheta\) for \(\rho_2\) was found.

**Plausibility verdict:** a strict \(\liminf_n\rho_2(C_7^n)^{1/n}<\vartheta(C_7)\) is **not plausible**. All available data (\(n=1..4\) certified bounds, normalized ratios, halving deficits, Aitken overshoot, geometric fit) point to \(a_n\uparrow\vartheta=3.3176672074\) from below. This is an evidence-based verdict, not a proof; no finite-level number is claimed as a \(\Theta\) bound.

## 4. Files written

* `README.md` (full report), `submission.md` (this summary).
* `scripts/rho2lib.py` — dense + symmetry-reduced rho_2, exact alpha MILP.
* `scripts/01_rho2_calibration.py` → `outputs/01_rho2_calibration.json`.
* `scripts/02_rho2_products.py` → `outputs/02_rho2_c5sq.json`, `outputs/02_rho2_c7sq.json`.
* `scripts/03_asymptotics_analysis.py` → `outputs/03_asymptotics_analysis.json`.

All commands use `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 5. Bottom line

\(\rho_2\) is a genuine strengthening of theta at finite \(n\) (e.g. \(C_7\): 3 vs 3.3177; \(C_7^2\approx10.01\) vs 11.0069), but its fixed-level-2 root sequence is supermultiplicative and monotonically climbing toward \(\vartheta\); no evidence supports a strict sub-theta limit. Bucket 27's theta-tightness proof is verified for the weaker Terwilliger/k-point hierarchy, not directly for \(\rho_2\) as written. Corridor unchanged: \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
