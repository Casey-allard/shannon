# Pod S / W3 Phase 6 — general finite H3 constant theory

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-80, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase6/pod_s_spectral/w3_h3_general/` only |
| status | phase-6 complete; **best lower bound improved to \(C\ge2.29085\) (numerical, Paley37; conservative \(2.28955\))**; universal constant still **open**; no unbounded-ratio falsifier |

## 0. One-screen answer

1. **Paley graphs give a new exact-capacity theorem and the best H3 lower bound.**
   For any Paley graph \(P_q\) (\(q\equiv1\bmod4\) prime power),
   \[
   \boxed{\Theta(P_q)=\vartheta(P_q)=\sqrt q.}
   \]
   Proof: \(P_q\) is self-complementary and vertex-transitive, so \(\vartheta(P_q)=\sqrt q\) and \(\vartheta(P_q^2)\le\vartheta(P_q)^2=q\). For any non-square slope \(m\), the line \(\{(x,mx):x\in\mathbb F_q\}\) is an independent set of \(P_q\boxtimes P_q\) of size \(q\) (for \(x\ne x'\), \(d=x-x'\) and \(md\) cannot both be squares). Hence \(\alpha(P_q^2)\ge q\), so \(\alpha(P_q^2)=q\) and \(\rho_2(P_q^2)=q\) exact by sandwich; \(n\)-th roots give \(\Theta(P_q)\ge\sqrt q=\vartheta(P_q)\).

2. **Numerical \(\rho_2(P_q)\) and new H3 ratio lower bounds.** Invariant SDP (same subgroup as Phase 1/w2) gives:

| q | exact \(\alpha(P_q)\) | \(\alpha(P_q^2)\) | \(\rho_2(P_q)\) numerical | \(R(P_q,P_q)=\rho_2(P_q^2)/\rho_2(P_q)^2=q/\rho_2(P_q)^2\) | conservative \(R\) | \(\Theta/\rho_2=\sqrt q/\rho_2\) |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 3 | 13 | 2.99999999988 | **1.444444** | 1.443482 (\(\rho_2\le3.001\)) | 1.20185 |
| 17 | 3 | 17 | 3.000000000008 | **1.888889** | 1.887630 (\(\rho_2\le3.001\)) | 1.37437 |
| 29 | 4 | 29 | 4.003817240 | **1.809046** | 1.803471 (\(\rho_2\le4.01\)) | 1.34501 |
| 37 | 4 | 37 | 4.018854971 | **2.290852** | **2.289547** (\(\rho_2\le4.02\)) | **1.51356** |

   * \(\alpha(P_q)\) exact by HiGHS MILP (q≤37; all fast). \(\alpha(P_q^2)=q\) exact by the line code + theta sandwich.
   * **Certification caveat:** only Paley13 has the exact rational/HiGHS certification from w2 (`alpha(P13^2)=13`). The \(\rho_2\) and \(R\) values for P17/P29/P37 are numerical SCS outputs (status optimal; eps 1e-8,1e-8,1e-6; runtimes 19.5s/122.9s/36.7s) pending independent certification. Paley37 conservative with \(\rho_2\le4.02\) already gives \(C\ge2.28955\).
   * Best previous: Paley13 \(13/9=1.44444\) (w2), Q² \(21/4.00657^2=1.30820\), \(C_5^2=5/4=1.25\). **New best: \(R(P_{37},P_{37})\approx2.29085\) (conservative 2.28955).**
   * Also new largest observed \(\Theta/\rho_2\): \(1.51356\) at Paley37 (previous max G27 \(1.5\)).

3. **\(\alpha=2\) complements / Mycielski complements do not give a falsifier yet.**
   * For \(G=\bar H\) with \(H\) triangle-free (\(\alpha(G)=2\)), \(G^2\) independent sets = cliques of \(H^{\vee2}\); each edge of a clique is coloured by a coordinate with each colour class triangle-free, so \(\alpha(G^2)\le R(3,3)-1=5\) (w2). C5 and Mycielski complements \(M_k\) attain \(5\); \(\alpha(M_k^2)=5\) exactly for all k, \(\rho_2(M_k)=2\), so \(R(M_k,M_k)\ge5/4\) but the n=2 Ramsey cap prevents improvement there.
   * Higher powers: \(\alpha(G^n)=\omega(H^{\vee n})\le R_n(3)\) (n-colour triangle Ramsey), but multicolor triangle Ramsey numbers grow superexponentially in n, so this does not give a uniform bound; conversely no growth lower bound for fixed \(H_k\) is proved.
   * Whether \(\sup\{\Theta(G):\alpha(G)\le2\}<\infty\) is a well-known open question (Alon, ISIT 2009); Xu–Radziszowski show the supremum over α=2 is not attained by a finite power. Mycielski complements remain an unresolved candidate, not a falsifier. Other α=2 vertex-transitive complements (Clebsch, Hoffman–Singleton, Gewirtz) are capped by 5/4 at n=2 similarly and cannot beat Paley37 there.

4. **Universal constant status: OPEN.** Phase 5 proved the general size-dependent bound
   \(R(G,H)\le\min(|G|/\rho_2(G),|H|/\rho_2(H))\le\min(|G|,|H|)\) via single-fiber marginalization. No refinement (conditioning, dual rounding, entropy weights) gave a universal C. Constant H3 implies the necessary condition \(C\ge\Theta(G)/\rho_2(G)\) for every G (iterate \(\rho_2(G^n)\le C^{n-1}\rho_2(G)^n\), use \(\alpha(G^n)\le\rho_2(G^n)\)). Current lower bounds: \(C\ge\max(5/4,\ 21/\rho_2(Q)^2,\ R(P_{37},P_{37}))\approx2.29085\) numeric (2.28955 conservative); \(\Theta/\rho_2\) reaches 1.51356 at Paley37.
   * **Paley conditional falsifier:** if along any sequence of Paley orders \(\rho_2(P_q)=o(\sqrt q)\), then \(\Theta(P_q)/\rho_2(P_q)\to\infty\), refuting every universal C. Numerically \(\rho_2(P_q)/\sqrt q=0.832,0.728,0.743,0.661\) for q=13,17,29,37; not a proof. Known clique upper bound \(\alpha(P_q)\le\sqrt{q/2}+1\) (Hanson–Petridis) only yields \(q/\alpha^2\gtrsim2\), not unboundedness.
   * **Exact missing lemma:** a rounding/conditioning construction from any feasible \(\mu\) on \(G\boxtimes H\) to feasible factor pseudoexpectations with product objective \(\ge O/C\), or a proof of \(\sup_G\Theta(G)/\rho_2(G)<\infty\); falsifier: explicit family with unbounded \(\Theta/\rho_2\) (Paley q with \(\rho_2(P_q)=o(\sqrt q)\) is a concrete target; Mycielski complements an open α=2 target).

## 1. Calibrations

* C5: \(\alpha=2,\rho_2=2,\Theta=\sqrt5,\vartheta=\sqrt5\); \(R(C5,C5)=5/4\) exact; C5² ratio =1; C5^4 etc bounded.
* G27: \(\alpha=6,\rho_2=6,\vartheta=9\); \(d=\vartheta/\rho_2=1.5\) (calibration of theta comparator).
* Paley table as above; line code conflict-free verified for q=13,17,29,37.
* Q: \(\alpha=4,\rho_2\le4.00657,\Theta\ge\sqrt{21}\); \(R(Q,Q)\ge1.30820\).

## 2. Files and reproduction

Under `runs/phase6/pod_s_spectral/w3_h3_general/`:
* `scripts/01_paley_h3.py` → `outputs/01_paley_h3.json` (Paley table, line codes, exact alphas, R bounds, theta ratios).
* `scripts/02_alpha2_and_obstructions.py` → `outputs/02_alpha2_and_obstructions.json` (α=2/Ramsey/Mycielski/open-question notes and Paley conditional).
* `scripts/03_paley_rho2.py` → optional reproduction of invariant SDP for a chosen Paley q (imports read-only Phase-1 `rho2_lib`).
* `outputs/03_phase6_summary.json` — compact machine-readable summary.

Commands with pinned Python and `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`:
`scripts/01_paley_h3.py`, `scripts/02_alpha2_and_obstructions.py`; optional `scripts/03_paley_rho2.py 37 1e-6 20000`. No writes outside scope; no git, no package installs, no `__pycache__`.

## 3. Bottom line

The Paley family is now the best source of H3 lower bounds: \(\Theta(P_q)=\sqrt q\) is exact, and \(R(P_{37},P_{37})\approx2.29085\) (conservative \(2.28955\)) supersedes Paley13 \(1.44444\), Q² \(1.30820\), C5² \(1.25\). Universal constant \(C\) remains open; no unbounded-ratio family proved. If \(\rho_2(P_q)/\sqrt q\to0\) along Paley orders, constant H3 is false; otherwise a universal C requires a genuinely new rounding inequality. No finite-level value is a \(\Theta(C_7)\) bound; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
