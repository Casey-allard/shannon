# W3 Phase-6 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-80, tree-6be26c8968d658d3). **Scope:** only `runs/phase6/pod_s_spectral/w3_h3_general/`. No git, no package installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Paley theorem and new best H3 lower bound

**Proved:** for Paley \(P_q\) (prime \(q\equiv1\bmod4\)),
\[
\Theta(P_q)=\vartheta(P_q)=\sqrt q.
\]
Reason: \(P_q\) self-complementary + vertex-transitive \(\Rightarrow \vartheta(P_q)=\sqrt q\) and \(\vartheta(P_q^2)\le q\); the line \(\{(x,mx):x\in\mathbb F_q\}\) with non-square slope \(m\) is an independent set in \(P_q^2\) of size \(q\), so \(\alpha(P_q^2)=q\) and \(\rho_2(P_q^2)=q\) exact; taking roots gives \(\Theta\ge\sqrt q=\vartheta\).

| q | exact α(Pq) | α(Pq²) | ρ2(Pq) numeric (SCS) | R(Pq,Pq)=q/ρ2² | conservative R | Θ/ρ2 |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 3 | 13 | 2.99999999988 | **1.444444** | 1.443482 | 1.20185 |
| 17 | 3 | 17 | 3.000000000008 | **1.888889** | 1.887630 | 1.37437 |
| 29 | 4 | 29 | 4.003817240 | **1.809046** | 1.803471 | 1.34501 |
| 37 | 4 | 37 | 4.018854971 | **2.290852** | **2.289547** | **1.51356** |

- Best previous: Paley13 13/9=1.44444 (w2), Q² 1.30820, C5² 1.25. **New best: \(R(P37,P37)\approx2.290852\) numeric; conservative \(\rho_2(P37)\le4.02\) gives \(\ge2.289547\).** New largest \(\Theta/\rho_2=1.51356\) (beats G27 1.5).
- **Certification caveat:** only Paley13 has exact rational/HiGHS certificate from w2 (`alpha(P13²)=13`). P17/P29/P37 rho2/R are numerical SCS outputs (status optimal; 19.5s/122.9s/36.7s) pending independent certification; line codes verified conflict-free for all four. α(P_q) exact via HiGHS; α(Pq²)=q by line+theta sandwich.

## 2. α=2 complements / Mycielski obstruction

For \(G=\bar H\) with H triangle-free (\(\alpha(G)=2\)): \(G^2\) independent sets = cliques in \(H^{\vee2}\); coloring edges by a witnessing coordinate gives triangle-free colour classes, so \(\alpha(G^2)\le R(3,3)-1=5\) (w2). Mycielski complements \(M_k\) attain 5 exactly (\(\alpha(M_k^2)=5\) all k), \(\rho_2(M_k)=2\); so \(R(M_k,M_k)\ge5/4\) but n=2 cannot improve further. Higher powers: \(\alpha(G^n)=\omega(H^{\vee n})\le R_n(3)\), but multicolor triangle Ramsey grows superexponentially, so no uniform bound; no fixed-H growth lower bound either. Whether \(\sup\{\Theta(G):\alpha(G)\le2\}<\infty\) is open (Alon ISIT 2009; Xu–Radziszowski). Other α=2 vertex-transitive complements (Clebsch, Hoffman–Singleton, Gewirtz) are likewise capped at 5/4 at n=2 and cannot beat Paley37 there.

## 3. Universal constant C: still OPEN

Phase-5 size-dependent theorem remains \(R(G,H)\le\min(|G|/\rho_2(G),|H|/\rho_2(H))\le\min(|G|,|H|)\). No refined marginalization/conditioning/entropy rounding produced a universal constant. Constant H3 necessarily implies \(C\ge\Theta(G)/\rho_2(G)\) for every G. Current best lower bounds: \(C\ge\max(5/4,\ 21/\rho_2(Q)^2,\ R(P37,P37))\approx2.29085\) numeric (2.28955 conservative). **Paley conditional falsifier:** if \(\rho_2(P_q)=o(\sqrt q)\) along a Paley sequence, then \(\Theta(P_q)/\rho_2(P_q)=\sqrt q/\rho_2(P_q)\to\infty\), refuting every finite constant. Numerics \(\rho_2(P_q)/\sqrt q=0.832,0.728,0.743,0.661\) for q=13,17,29,37 (not a proof); known clique bound \(\alpha(P_q)\le\sqrt{q/2}+1\) only gives \(q/\alpha^2\gtrsim2\), not unbounded.

## 4. Calibration

C5: α=2, ρ2=2, Θ=θ=√5, R=5/4 exact. G27: α=6, ρ2=6, θ=9, d=1.5. Paley table above. Q: α=4, ρ2≤4.00657, Θ≥√21, R(Q,Q)≥1.30820.

## 5. Files

Under `runs/phase6/pod_s_spectral/w3_h3_general/`:
* `scripts/01_paley_h3.py` → `outputs/01_paley_h3.json` (Paley table, line codes, exact alphas, R bounds, Θ/ρ2).
* `scripts/02_alpha2_and_obstructions.py` → `outputs/02_alpha2_and_obstructions.json` (α=2/Ramsey/Mycielski/open notes).
* `scripts/03_paley_rho2.py` (optional invariant SDP reproduction for chosen q).
* `outputs/03_phase6_summary.json` (summary).

All commands pinned with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 6. Verdict / missing lemma

Best constant lower bound improved to **\(C\ge2.290852\)** numeric (conservative 2.289547) via Paley37; Paley17 gives 1.888889. Universal C remains open; no unbounded family proved. Missing lemma: a universal rounding/conditioning inequality or proof \(\sup_G\Theta(G)/\rho_2(G)<\infty\). Falsifier target: Paley sequence with \(\rho_2(P_q)=o(\sqrt q)\) (or α=2 complement with unbounded Θ). No finite-level value is a Θ(C7) bound; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
