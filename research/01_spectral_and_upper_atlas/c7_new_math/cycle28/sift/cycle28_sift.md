# Cycle 28 Target D (`@inventor-sift`) — Non-$S_3$ / $k$-Copy Tensorized Slice-Rank Dichotomy & Exact Galois / Entropy Barriers (`Final Sprint 3 of 3`)

**Mission:** Execute Cycle 28 (`Sprint 3 of 3`, Option 1 / Option A1) Subgoals `M28-S1` and `M28-S2` under [CYCLE28_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/CYCLE28_PLAN.md):
1. **`M28-S1`:** Test asymmetric / non-shift-invariant 3-point Lovász + McCormick SDPs, strong-product-admissible $3$-tensor slice rank / CLP polynomial bounds / matricized nuclear norms, and $k$-copy active-shell vs non-active-shell Fourier cross-moments across `C5`, `C7`, `C7_compl`, `C5_sq`, `C7_sq`, `C5 x C7`, and `C5^{4,6}_{lin,nonlin}` vs `C7..C7_p6(1109)`.
2. **`M28-S2`:** Prove the exact degree-3 algebraic irrationality obstruction ($\alpha(C_7^{\boxtimes n}) < \vartheta(C_7)^n$ strictly for every finite $n \ge 1$ via Galois conjugates) and quantify the exact Lovász-rounding / random-code / Körner-entropy barriers separating `3.258839180620259` from $\vartheta(C_7) = 3.317667207394096$.

**Verification Artifact:** [verify_cycle28_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/sift/verify_cycle28_sift.py) | **JSON Data:** [cycle28_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/sift/cycle28_sift_results.json)  
**Standalone Run:** `14.894s`, exit `0`, zero warnings (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error`), `gate_harness.py`: `FULL_PASS` (`6.543s`), Probe 2 Galois cross-check `max_err = 4.20e-05` (`0` integer-trace mismatches for $n=1..12$).

---

## Gate `G1–G4` Scorecard & Final Option-1 Bracket

| Gate | Verdict | Verified Evidence (Cycle 28) |
| :--- | :--- | :--- |
| **`G1` ($C_5^{2m}$ non-violation)** | **PASS (Audit)** | Non-$S_3$ McCormick 3-point SDP preserves `C5=2.236068`; adding 3-wise edge zeroing (even without $S_3$) breaks `G1` (`C5=2.000000 < sqrt(5)`). Strong-product-admissible slice rank enforces $\mathrm{sr}_{\mathbb{F}}(T) \ge 3$. Optimal $C_5^{2..6}$ codes have `frac_active_L2 = 0.0`. |
| **`G2` (Complement lock & calibration)** | **PASS** | `Haemers27=6`, `K(7,3)=15`, `C7_compl_p4=17`; non-$S_3$ McCormick gives `C7_compl=2.109916` (`C7*C7_compl=7.000000`), whereas 3-wise zeroing breaks `G2` (`C7_compl=2.000000`). |
| **`G3` (Submultiplicativity)** | **PASS (Audit)** | Strong-product-admissible $\tilde{\mathrm{sr}}_{\mathbb{F}}(T) = \lim_{n\to\infty}\mathrm{sr}_{\mathbb{F}}(T^{\otimes n})^{1/n}$ satisfies `G3` automatically; 3-wise edge zeroing fails `G3` (`C5^2 = 5.000000 > 2.000000^2`). |
| **`G4` (Strict $< 3.317667$ tensorizable cut)** | **FAIL** | Non-$S_3$ 3-point McCormick collapses via $P_{ab}=X_a X_b$ to $\vartheta(C_7)=3.317667$; 3-wise zeroing fails `G1/G3`; 3-tensor nuclear norm collapses to `|V|=7.0`; `CLP_3` saddlepoint is `6.156205`; finite-$n$ $\mathrm{sr}(T)\ge 4$ (`C7`), $\ge 11$ (`C7_sq`). Bracket stays `[3.258839180620259, 3.317667207394096]`. |

---

## 1. Theorem S28.1 (`M28-S1`): Non-$S_3$ 3-Point Dichotomy & Strong-Product-Admissible $3$-Tensor Obstructions

### 1.1 Exact Non-$S_3$ 3-Point Lovász + McCormick SDP Dichotomy
Coupling Lovász's shift-invariant PSD matrix $M_X \succeq 0$ ($X_0 = 1$, $X_e = 0$, $0 \le X_a \le 1$) with the non-$S_3$ 3-point PSD matrix $\begin{pmatrix} 1 & X^T \\ X & P^{(1)} \end{pmatrix} \succeq 0$ and McCormick inequalities ($0 \le P_{a,b} \le X_a, X_b$ and $1 - X_a - X_b + P_{a,b} \ge 0$, reflection-invariant only):

| Graph | Without 3-Wise Edge Zero (`rank1` feasible) | With 3-Wise Edge Zero ($P_{n_1,n_2}=0$ on $n_1-n_2 \in E$) | Outcome |
| :--- | ---: | ---: | :--- |
| `C5` | `2.23606798` | `2.00000000` | Rank-1 collapses to $\vartheta$; 3-wise fails `G1` |
| `C7` | `3.31766721` | `3.00000000` | Rank-1 collapses to $\vartheta$; 3-wise drops to $\alpha(C_7)$ |
| `C7_compl` | `2.10991626` | `2.00000000` | 3-wise breaks `G2` (`2.000000 < 2.109916`) |
| `C5_sq` | `4.99999995` | `4.99999998` | 3-wise breaks `G3` (`5.0 > 2.0^2`) |
| `C7_sq` | `11.00691569` | — | Rank-1 collapses to $\vartheta(C_7)^2$ |
| `C5 x C7` | `7.41852938` | — | Rank-1 collapses to $\vartheta(C_5)\vartheta(C_7)$ |

**Theorem S28.1(a):** Any non-$S_3$ 3-point SDP over $(X, P^{(1)})$ with $M_X \succeq 0$, $\begin{pmatrix} 1 & X^T \\ X & P^{(1)} \end{pmatrix} \succeq 0$, and McCormick constraints **without** 3-wise edge zeroing admits the exact rank-1 extension $P_{a,b} = X_a X_b$, collapsing identically to Schrijver/Lovász $\vartheta'(G) = \vartheta(G)$. Conversely, **any** 3-point relaxation enforcing $P_{n_1, n_2} = 0$ on $n_1 - n_2 \in E$ (even without $S_3$!) collapses $C_5$ to $\alpha(C_5) = 2$ because its two non-edges $\{2, 3\}$ satisfy $3 - 2 = 1 \in E$, forcing $1 \ge X_2 + X_3$ via PSD and breaking `G1`/`G3`.

### 1.2 Strong-Product-Admissible $3$-Tensor Slice Rank, CLP Degrees & Nuclear Norm
**Theorem S28.1(b):** For a $3$-tensor $T \in \mathbb{F}^{V^3}$ to enforce $T^{\otimes n}|_{I^3} = I_{|I|}$ across all $n \ge 1$ and independent sets $I \subset V(G^{\boxtimes n})$, it is necessary and sufficient that $T(x,x,x) = 1$ and $\mathrm{supp}(T) \subseteq \{\text{cliques with repetitions}\}$ ($K_1 \cup K_2$-reps on triangle-free $C_5, C_7$). Consequently:
- **Slice Rank (`G1`/`G3`-sound):** $|I| \le \mathrm{sr}_{\mathbb{F}}(T^{\otimes n})$ holds universally, forcing $\mathrm{sr}_{\mathbb{F}}(T) \ge 3$ on $C_5$ (attained by explicit rank-3 $I + \frac{1}{2\cos(\pi/5)} A_{C_5}$), $\ge 4$ on $C_7$ (attained by 4-clique partition $\{0,1\},\{2,3\},\{4,5\},\{6\}$), $\ge 11$ on $C_7^{\boxtimes 2}$, and $\ge 35$ on $C_7^{\boxtimes 3}$.
- **Croot–Lev–Pach Polynomial Degrees:** Over $\mathbb{F}_5$, 2-var $\deg=2$ (`3.834437`), 3-var min $\deg=2$ (`3.033946`). Over $\mathbb{F}_7$, 2-var $\deg=4$ (`6.156205`), 3-var min $\deg=6$ (`6.156205`), both far above $\vartheta(C_7)$.
- **Matricized $V \times V^2$ Nuclear Norm:** Minimizing $\|M_T\|_*$ over all admissible $3$-tensors collapses exactly to $|V|$ (`5.000000` on `C5`, `7.000000` on `C7`, `7.000000` on `C7_compl`) because the $(x, (x,x))$ diagonal identity submatrix bounds $\|M_T\|_* \ge |V|$.

### 1.3 $k$-Copy Active vs Non-Active Fourier Shell Cross-Moments
Testing `frac_active_L2` (mass on $\{0, \pm ((m-1)/2)\}^n \setminus \{0\}$), `active_L4`, `nonactive_L4`, `cross_AAn`, and `overlap_L3_norm` confirms:
- On **every** optimal $C_5^{2m}$ code (`C5_sq`, `C5^4_{lin,nonlin}`, `C5^6_{lin,nonlin}`), `frac_active_L2 = 0.0`, `active_L4 = 0.0`, `cross_AAn = 0.0`, and `pure_AAA = 0.0` identically (100% of non-DC mass sits in $N_n$ where $Z_n = 0$).
- On $C_7^n$, `frac_active_L2` drops `0.8415` (`C7`) $\to$ `0.0636` (`C7_sq`) $\to$ `0.0712` (`C7_cube`) $\to$ `0.0096` (`C7_p4`) $\to$ `0.0115` (`C7_p5`) $\to$ `0.0186` (`C7_p6(1109)`), while `nonactive_L4` (`C5^6_nonlin125=20.16` vs `C7_p5=5.242, C7_p6=2.852`) and `overlap_L3_norm` (`C5^6_nonlin125=6.822` vs `C7_p5=11.493, C7_p6=4.562`) still cross over (`G1` fail).

---

## 2. Theorem S28.2 (`M28-S2`): Exact Galois Degree-3 Obstruction & Rounding/Entropy Barriers

### 2.1 Exact Algebraic Degree-3 Obstruction ($\alpha(C_7^{\boxtimes n}) < \vartheta(C_7)^n$ for All Finite $n \ge 1$)
Let $\vartheta_1 = \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.317667207394096$ and $u_1 = \vartheta(\overline{C_7}) = 7/\vartheta_1 = 2.109916264174742$.
1. **Minimal Polynomials & Galois Group:** $\vartheta_1$ is a root of $P_7(t) = t^3 + 7t^2 - 49t + 49 = 0$, while $u_1$ satisfies $U_7(u) = u^3 - 7u^2 + 7u + 7 = 0$, which is **Eisenstein at $p = 7$**, proving $[K : \mathbb{Q}] = 3$ irreducibility. The discriminant $\Delta(P_7) = 153664 = 392^2$ is a perfect square, giving $\mathrm{Gal}(K/\mathbb{Q}) \cong C_3$ with conjugates:
   $$t_1 = 3.317667207394096, \qquad t_2 = 1.274126679085450, \qquad t_3 = -11.591793886479543.$$
2. **Strict Finitary Obstruction ($\forall n \ge 1$):** Because $|t_3| > t_1 > t_2 > 1$, the conjugates $t_1^n, t_2^n, t_3^n$ are pairwise distinct for **every** integer $n \ge 1$ ($t_3^n < 0 < t_1^n$ for odd $n$; $|t_3|^n > t_1^n > t_2^n$ for even $n$). Hence $t_1^n$ has exact algebraic degree $3$ over $\mathbb{Q}$ and $t_1^n \notin \mathbb{Z}$ for all $n \ge 1$, forcing $\alpha(C_7^{\boxtimes n}) \le \lfloor \vartheta(C_7)^n \rfloor < \vartheta(C_7)^n$ strictly for every $n \ge 1$ (unlike $C_5$, where $\vartheta(C_5)^2 = 5 \in \mathbb{Z}$).
3. **Integer Power Traces & Liouville Norm Lower Bound ($n=1..12$ cross-checked against [Probe 2](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/coder/probe_ppt_rains_and_oddtorus_mpo_results.json), zero trace discrepancies):**
   - $S_1 = -7$, $S_2 = 147$, $S_3 = -1519$, $S_4 = 18179$, $S_5 = -208887$, $S_6 = 2427411$, $S_{12} = 5885832996995$.
   - For any integer $A \le \lfloor t_1^n \rfloor$, $|\mathrm{Norm}_{K/\mathbb{Q}}(A - t_1^n)| \ge 1$ forces $t_1^n - \alpha(C_7^{\boxtimes n}) \ge |A - t_2^n|^{-1}|A - t_3^n|^{-1} \sim (t_1 |t_3|)^{-n} = (38.457713)^{-n}$ (`3.28e-2` at $n=1$, `7.33e-4` at $n=2$, `9.55e-20` at $n=12$).

### 2.2 Lovász-Rounding, Random-Code, & Körner-Entropy Barriers
- **Lovász Embeddings:** Primal (`edges perp` in $\mathbb{R}^3$) has $\cos^2\alpha = \vartheta_7/7 = 0.47395246$, cap angle `46.4931 deg`, and non-edge overlaps $\langle u_0, u_2 \rangle = 0.801938$, $\langle u_0, u_3 \rangle = 0.356896$; Dual (`non-edges perp`, rank-$5$ in $\mathbb{R}^7$) has $c_1 = 1/(2\cos(\pi/7)) = 0.55495813 > 0$, handle angle `56.7006 deg`.
- **KMS Gaussian Hyperplane Rounding Collapse:** Orthogonalizing $u_x^{\otimes n} = r_n c^{\otimes n} + \sqrt{1-r_n^2}\, w_x$ gives handle overlap $r_n^2 = (\vartheta_7/7)^n = \vartheta(\overline{C_7})^{-n} \approx 2.109916^{-n}$ and edge correlation $-\epsilon_n = -r_n^2/(1-r_n^2)$. Under Gaussian threshold $t_n^2 = 2 n \ln 3$, the Mill's-ratio correlation factor $\epsilon_n t_n^2 \to 0$ exponentially (`1.9796` at $n=1$, `0.2692` at $n=5$, `0.01257` at $n=10$, `1.437e-5` at $n=20$), collapsing 1-round KMS rounding to the uniform expurgated rate $(7/3)^n = 2.333333^n$ (`2.336269` at $n=10$, `2.333335` at $n=20$), while the dual matrix $Z_7^{\otimes n}$ has strictly positive edge correlation $c_1 > 0$.
- **Entropy Gap:** Random expurgated (`2.333333`), Körner single-letter ($H_\kappa(C_7) = \log_2(7/3) = 1.222392$ bits $\implies 2^{\log_2 7 - H_\kappa} = 3.000000$), and finite-block `Wave25` (`3.258839180620259`) vs $\vartheta_7 = 3.317667207394096$ (`base_gap = 0.058828`, `entropy_gap = 0.025811 bits/sym`) and fractional packing $\alpha^*(C_7) = 3.5$.

---

## 3. Calibrations, `Rule #1`, & `gate_harness.py` Audit

- **Rule #1 Compliance:** `true` (Option-1 pure upper-bound & asymptotic barrier audit; zero minor finite-$n$ lower-bound bumps above `3.258839180620259`).
- **Alon (1998) Single-Target Soundness:** `true`.
- **Verified Sizes:** `C5=2`, `C5_sq=5`, `C5^4_lin25=25`, `C5^4_nonlin25=25`, `C5^6_lin125=125`, `C5^6_nonlin125=125`, `C7=3`, `C7_compl=2`, `C7_sq=10`, `Haemers27=6`, `K(7,3)=15`, `C7_compl_p4=17`.
- **`gate_harness.py` (`Lovasz_baseline_S28`, `6.543s`):** `FULL_PASS` (`C5=2.236068`, `C7=3.317667`, `C7_compl=2.109916`, `C5_sq=5.000000`, `C7_sq=11.006916`, `K2=1.0`, `Gilbert32=5.333333`, `Haemers27=9.000000`, `Schlafli27=3.000000`, `g3_submultiplicative=true`, `g2_compl_lock=true`).

---

## 4. Definitive 3-Cycle Option-1 Synthesis Verdict (`@inventor-sift` Track D)

1. **All Sifting / Fourier / Additive-Combinatorial / Slice-Rank Paths Close at or Above $\vartheta(C_7)$:** Across Cycles 24–28 (`S24–S28`), unweighted supersaturation (`1.4219^n < 1.8019^{-n}`), single/quadratic `c_I(z)` LPs (`Z_1 = 3.317667` with $n\ge 2$ nullspace collapse), `F159` Kelley–Meka $L^p$ (`C5^6_nonlin125` `G1` reversal), `F161`/`F182` motifs & cubic differences, $S_3$ and non-$S_3$ 3-point Lovász SDPs (rank-1 collapse to $\vartheta$ vs $C_5 \to 2$ `G1`/`G3` break), strong-product $3$-tensor nuclear norms (`|V|`), and $\mathbb{F}_7$ CLP polynomial bounds (`6.1562`) either collapse to Lovász $\vartheta_7 = 3.3176672074$, fail `G1`/`G3` via $C_5$, or sit strictly above $\vartheta_7$.
2. **Exact Bracket & Theoretical Diagnosis:** $\Theta(C_7) \in [3.258839180620259, 3.317667207394096]$ remains open asymptotically, with $\alpha(C_7^{\boxtimes n}) < \vartheta(C_7)^n$ strictly proved for every finite $n \ge 1$ (`Thm S28.2`, Eisenstein degree-$3$ $U_7$ / $P_7$) while KMS 1-round hyperplane rounding collapses exponentially to $(7/3)^n$. Breaking `[3.258839, 3.317667]` from above requires an invariant that avoids both 3-wise edge zeroing on $C_5$ and rank-1 product extensions $P = X X^T$ (or directly evaluates asymptotic tensor quantum functionals $F_\theta$ beyond single-flattening nuclear/spectral bounds); breaking it from below requires structured multi-letter algebraic constructions beating the `0.025811 bits/sym` residual entropy gap.
