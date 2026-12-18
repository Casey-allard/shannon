# Generation 24 Phase A Report — Wild Explorer #2 (`gen24/wild2/`)

**Author:** `@theorist-wild2`  
**Mission (`#415`):** (1) Design & test $\boxtimes$-submultiplicative non-fitting higher-order umbrella / spherical-design / projector-frame ($P_i P_j = 0$ on non-edges) invariants (3-way/4-way or non-$L^2$ Schatten/moment objectives) under `G1`–`G3`; (2) Attack the remaining PFR Branch-3 window $\delta \in [0.0163, 0.1395]$ using collective spectral / additive-combinatorial contractions on `HeavyEdge` subspaces (incorporating `G76(c)` and non-1D-factorized `G75(a)` $\tilde{\phi}_3$).  
**Standalone Verification Script:** [`verify_gen24_wild2.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild2/verify_gen24_wild2.py) — **`4.72s`**, 1T (`RAYON/OMP/OPENBLAS=1`), `2 GiB` (`prlimit --as=2147483648`), `-B -u -W error`, exit `0`, zero warnings, zero cross-track/oracle/red-team imports.

---

## Executive Summary

Generation 24 Phase A delivers three complete, independently verified theorems (`Thm W2-18`, `Thm W2-19`, `Thm W2-20`) spanning both missions:

1. **`Thm W2-18(a)–(b)` [Mission 1 — 8-Line Polar+Operator-Jensen Seal of ALL Schatten-$q$ Projector-Frame Invariants $\Phi_q(G) \ge \vartheta(G)$ & Higher-Order Umbrella `G1/G3` Dichotomy]:**
   - **(a) Zero-Computer Polar + Operator-Jensen Theorem:** For EVERY graph $G$, EVERY $q \in [1, \infty)$, EVERY rank $r \ge 1$, EVERY rank-$r$ projector frame $\{P_i\}$ ($P_i P_j = 0$ on non-edges), and EVERY (possibly indefinite or **non-Hermitian** complex!) handle $H \in \mathbb{C}^{d \times d}$, the $\boxtimes$-submultiplicative (`G3`) invariant
     $$\Phi_q(G) \;:=\; \inf_{\{P_i\},\, H} \frac{\|H\|_{S_q}^q \, r^{q - 1}}{\bigl(\min_{i \in V} |\operatorname{Tr}(H P_i)|\bigr)^q}$$
     is 100% sound (even with arbitrary vertex phases $e^{i\theta_i}$) and obeys
     $$\vartheta(G) \;=\; \Phi_1(G) \;\le\; \Phi_q(G) \;\le\; \min\bigl(\vartheta(G)^q,\; \Phi_{\mathrm{Hol}}(G)\bigr), \qquad \lim_{q \to \infty} \Phi_q(G) \;=\; \Phi_{\mathrm{Hol}}(G) \;\le\; \xi_f(G),$$
     where $\Phi_{\mathrm{Hol}}(G) := \inf_{\{P_i\}} \exp\!\bigl(C_{\mathrm{Holevo}}(i \mapsto \tfrac{1}{r} P_i)\bigr)$ (`W2-24-1` exact Rényi–Holevo dual), permanently sealing all non-$L^2$ Schatten-$q$ projector-frame handles at $\ge \vartheta(G)$ (`100/100` random indefinite/non-Hermitian handles stress-tested on each of $C_5, C_7, C_7^c$).
   - **(b) Degree-$2m$ Spherical-Design / Polynomial-Frame Dichotomy:** Every PSD ($C \succeq 0$ on $\mathrm{Sym}^m(\mathbb{C}^d)$) or decomposable PPT ($C = A + B^\Gamma$ at $m = 2$, $A, B \succeq 0$) trace-bound handle collapses identically to $\ge \vartheta(G)$ via lifted ORs. Conversely, replacing $\operatorname{Tr}(C)$ with the separable orthonormal-frame supremum $M_{\mathrm{ON}}(f) := \sup_{\text{ON } \{v_a\}} \sum_a f(v_a)$ on the PSD umbrella bump $f_m(v) = \sum_{j=0}^4 \langle u_j, v \rangle^{2m} / f_m(u_0)$ on $C_5$ (`d=3`) drops strictly below $\sqrt{5}$ by $m = 8$ (`M_ON(f_8) = 2.047810 < 2.236068`, `M_ON(f_{12}) = 2.006359`), **explicitly refuting BOTH Gate `G1` AND Gate `G3`** ($M_{\mathrm{ON}}(f_8^{\otimes 2}) \ge 5.0 > 4.1935 = M_{\mathrm{ON}}(f_8)^2$). Isolates **non-decomposable positive biquadratic $\otimes$-submultiplicative frame norms** as the sole unsealed corner of degree-4 umbrella frames.
2. **`Thm W2-19(a)–(b)` [Mission 2 — Unweighted Hoffman Closure of ALL Spectral-Expander Branch-3 Subspaces Across $\delta \in [0.0163, 0.1395]$]:**
   - **(a) Zero-Weight-Decay Expander Theorem:** Unlike Fourier's isotropic $K_\beta^{\otimes n}$ (`G74(a)`), which exponentially penalizes heavy edges by $\beta^{\mathrm{wt}(e)}$ (leaving $\delta \in [0.0163, 0.1395]$ open when `med b_max` drops to `0.6360` at `(13,5)`), **unweighted Hoffman (`c_e \equiv 1`)** has zero weight decay! For EVERY Branch-3 subspace ($|E_U| = 7^{\delta n}, \delta > 0$) with ANY polynomial spectral gap $-\lambda_{\min}(A_U) \le |E_U|^{1-\eta}$ (in particular random/Bernstein $O(\sqrt{n}\,7^{\frac{\delta}{2}n})$), unweighted Hoffman contracts exponentially as $O(\sqrt{n})\, 7^{(R_U - \frac{\delta}{2})n} \ll \vartheta_7^n$, closing the **entire** window $\delta \in [0.0163, 0.1395]$ (indeed ALL $\delta > 0$)!
   - **(b) Critical-Rate `(10,4) -> (12,5) -> (13,5)` Exact FFT Census (`|U|` up to `5.76M`):** On `HeavyEdge` codes, $-\lambda_{\min}/|E_U|$ plunges from `0.7638` (`(10,4)`) and `0.8002` (`(12,5)`) down to **`0.5247`** at critical-rate `(13, 5)` (`med nE = 84`, `Rand: 0.5141`), where unweighted Hoffman beats BOTH ambient $B_{\alpha_1}$ (`3.0509` vs `3.1940`) AND Fourier's `G23-F2` $B_{\beta_{\max}}$ (`max = 3.0553 < 3.0625`).
3. **`Thm W2-20(a)–(c)` [Mission 2 — Adversarial `HeavyEdge` Non-Expander $U_{\mathrm{rep}}$, Inverse Hyperplane Law, & Non-Product Additive $\tilde{\phi}_3$]:**
   - **(a) Explicit `HeavyEdge` Non-Expander $U_{\mathrm{rep}} = \Delta_b(C_7^{\boxtimes d}) \oplus U_{\mathrm{EF}}$:** Repeating each coordinate of $C_7^{\boxtimes d}$ $b$ times yields a 100% `HeavyEdge` Branch-3 subspace (`min_wt = b`, `|E_U| = 3^d - 1`) with constant $-\lambda_{\min}/|E_U| \to 0.267313$ (evading unweighted Hoffman's exponential decay AND degrading ambient $B_{\alpha_1}$ to $(1+2\alpha_1^b)^{-d}$), YET exact graph isomorphism $C_7^{\boxtimes n}[U_{\mathrm{rep}}] \cong C_7^{\boxtimes d} \boxtimes \overline{K_{|U_{\mathrm{EF}}|}}$ proves true anisotropic Lovász theta still collapses exponentially as **$0.473952^d |U_{\mathrm{rep}}|$** (`Delta_3(C_7^3)`: `B_a1 = 141.97`, `Hoff = 82.37 >> exact theta = 36.517 == TH7^3`).
   - **(b) Inverse Hyperplane Edge-Exclusion Law:** Any Branch-3 subspace evading unweighted Hoffman ($-\lambda_U(\chi^*) = \gamma |E_U|$) MUST obey $|E_U \cap (\chi^*)^\perp|/|E_U| \le \frac{\cos(\pi/7) - \gamma}{1 + \cos(\pi/7)} < 0.473952$ (verified on 100% of sampled codes).
   - **(c) Additive Non-Product $\tilde{\phi}_3$ Threshold (`#415` Mission 2):** Evaluating $\Psi_3^{\mathrm{add}}(x,y) = \sum_{j=1}^n \tilde{\phi}_3(x_j, y_j)$ bypasses Wild `W31.4(b)`'s multiplicative sign-flip cancellation and stays $\le -0.054958$ on every active edge coordinate, turning globally negative iff union support exceeds $\frac{1}{1.054958} n = \mathbf{0.947905\,n}$ (vs always $\ge +0.309017\,n$ on $C_5$ `G1`).

---

## 1. Theorem W2-18: Polar + Operator-Jensen Seal of $\Phi_q(G)$ & Higher-Order Umbrella Dichotomy

### Statement & Proofs (`Thm W2-18`)
- **(a) Soundness, Exact `G3`, & 8-Line Collapse of ALL Schatten-$q$ Projector-Frame Invariants $\Phi_q(G) \ge \vartheta(G)$:**  
  For any rank-$r$ POR $\{P_i\}_{i \in V} \subset \mathbb{C}^{d \times d}$ ($P_i^2 = P_i = P_i^*$, $\operatorname{Tr}(P_i) = r$, $P_i P_j = 0$ on non-edges) and any complex matrix $H \in \mathbb{C}^{d \times d}$ with $m := \min_{i \in V} |\operatorname{Tr}(H P_i)| > 0$:
  1. *Soundness & Exact `G3` ($\forall q \in [1, \infty)$):* On any independent set $I$, choose phases $e^{-i\theta_i}$ so $e^{-i\theta_i}\operatorname{Tr}(H P_i) = |\operatorname{Tr}(H P_i)| \ge m$. Because $\{P_i\}_{i \in I}$ are pairwise orthogonal, $Q_I^{\mathrm{ph}} := \sum_{i \in I} e^{-i\theta_i} P_i$ has singular values `1` with multiplicity $r|I|$, so $\|Q_I^{\mathrm{ph}}\|_{S_p} = (r|I|)^{1/p}$ ($1/p + 1/q = 1$). Schatten Hölder gives $|I|\,m \le \operatorname{Tr}(H Q_I^{\mathrm{ph}}) \le \|H\|_{S_q} (r|I|)^{1/p} \implies |I| \le \|H\|_{S_q}^q r^{q-1} / m^q$. Exact multiplicativity of $\|H_1 \otimes H_2\|_{S_q}$ and $P_i \otimes Q_a$ proves $\Phi_q(G \boxtimes H) \le \Phi_q(G)\Phi_q(H)$.
  2. *8-Line Polar + Operator-Jensen Proof of $\Phi_q(G) \ge \vartheta(G)$:* Write SVD $H = U \Sigma V^*$ and set $H_{\mathrm{sym}} := \frac{1}{2}(U \Sigma U^* + V \Sigma V^*) \succeq 0$. For every $i \in V$, Cauchy–Schwarz on $A = \Sigma^{1/2}U^*, B = \Sigma^{1/2}V^*$ gives $|\operatorname{Tr}(H P_i)| = |\langle A P_i, B P_i \rangle_{\mathrm{HS}}| \le \|A P_i\|_F \|B P_i\|_F \le \operatorname{Tr}(H_{\mathrm{sym}} P_i)$, while $\|H_{\mathrm{sym}}\|_{S_q} \le \frac{1}{2}\|U\Sigma U^*\|_{S_q} + \frac{1}{2}\|V\Sigma V^*\|_{S_q} = \|H\|_{S_q}$. Now set $K := H_{\mathrm{sym}}^q \succeq 0$ ($\operatorname{Tr}(K) = \|H_{\mathrm{sym}}\|_{S_q}^q$). On an orthonormal basis $\{v_a\}_{a=1}^r$ of $\operatorname{im}(P_i)$, concavity of $t \mapsto t^{1/q}$ ($q \ge 1$) + Hölder gives
     $$\operatorname{Tr}(H_{\mathrm{sym}} P_i) = \sum_{a=1}^r \langle v_a, K^{1/q} v_a \rangle \le \sum_{a=1}^r \langle v_a, K v_a \rangle^{1/q} \le \bigl(\operatorname{Tr}(K P_i)\bigr)^{1/q} r^{1 - 1/q}.$$
     Raising to power $q$ cancels $r^{q-1}$ identically:
     $$\frac{\|H\|_{S_q}^q \, r^{q-1}}{\bigl(\min_i |\operatorname{Tr}(H P_i)|\bigr)^q} \;\ge\; \frac{\operatorname{Tr}(K)}{\min_i \operatorname{Tr}(K P_i)} \;\ge\; \vartheta(G).$$
     At $q = 1$, $H_{\mathrm{opt}} = (c c^*) \otimes I_r$ attains $\Phi_1(G) = \vartheta(G)$; for $q > 1$, $H_{\mathrm{opt}}$ gives $\vartheta(G)^q$. Moreover, by Schatten Hölder ($\frac{1}{q} + \frac{1}{q'} = 1$, $q' = \frac{q}{q-1} \in (1, \infty]$) and Sion minimax on $\rho(p) := \frac{1}{r}\sum_{i \in V} p_i P_i$ (`W2-24-1` patch),
     $$\Phi_q(G) \;=\; \inf_{\text{rank-}r\text{ POR }\{P_i\}} \frac{1}{r}\max_{p \in \Delta(V)} \exp\!\Bigl(H_{\frac{q}{q-1}}\bigl(\rho(p)\bigr)\Bigr), \qquad H_\alpha(\rho) = \frac{1}{1-\alpha}\ln\operatorname{Tr}(\rho^\alpha),$$
     which is non-decreasing in $q$ (since $H_\alpha$ decreases in $\alpha$) and converges as $q \to \infty$ ($q' \to 1^+$) to the **Holevo–projector invariant** $\Phi_{\mathrm{Hol}}(G) := \inf_{\{P_i\}} \exp\!\bigl(C_{\mathrm{Holevo}}(i \mapsto \tfrac{1}{r} P_i)\bigr) \le \xi_f(G)$ (since $S(\rho(p)) \le \ln d \implies \frac{1}{r}\exp(S(\rho(p))) \le d/r$; on the fixed $d=3$ Lovász ORs, $\exp(S(\rho_{\mathrm{unif}})) = 2.917498 < 3$ on $C_5$ and $2.876050 < 3$ on $C_7^c$). $\square$

- **(b) Degree-$2m$ Umbrella Polynomial-Frame Dichotomy (`G1/G3` Refutation of $M_{\mathrm{ON}}$):**  
  For any OR $\{u_i\} \subset \mathbb{C}^d$ and degree-$2m$ polynomial $f(v) = \langle v^{\otimes m}, C v^{\otimes m} \rangle$:
  1. If $C \succeq 0$, the trace bound $\operatorname{Tr}(C)/\min_i f(u_i)$ reduces to Lovász $\vartheta$ on the lifted OR $\{u_i^{\otimes m}\}$, hence $\ge \vartheta(G)$. For decomposable PPT $C = A + B^\Gamma$ at $m=2$ ($A, B \succeq 0$, `W2-24-2` patch), lifting to the **rank-2 POR** $P_i := (u_i u_i^* \otimes u_i u_i^*) \oplus (u_i u_i^* \otimes \bar{u}_i \bar{u}_i^*)$ ($P_i^2 = P_i$, $\operatorname{Tr}(P_i)=2$, $P_i P_j = 0$ on non-edges) with $K := A \oplus B \succeq 0$ gives $\operatorname{Tr}(K P_i) = f(u_i)$ identically (zero factor-of-2 loss) and $\operatorname{Tr}(K) = \operatorname{Tr}(A) + \operatorname{Tr}(B) = \operatorname{Tr}(C)$, so `Thm W2-18(a)` at $q=1$ yields $\operatorname{Tr}(C)/\min_i f(u_i) = \operatorname{Tr}(K)/\min_i \operatorname{Tr}(K P_i) \ge \Phi_1(G) = \vartheta(G)$.
  2. Replacing $\operatorname{Tr}(C)$ by the separable orthonormal-frame supremum $M_{\mathrm{ON}}(f) := \sup_{\text{ON } \{v_a\}} \sum_a f(v_a)$ on the **PSD** umbrella bump $f_m(v) = \sum_{j=0}^4 \langle u_j, v \rangle^{2m} / f_m(u_0)$ of $C_5$ (`d=3`) breaks $\sqrt{5}$ explicitly by $m = 8$, while on $C_5^{\boxtimes 2}$ the 5 mutually orthogonal product vectors $\{u_t \otimes u_{2t}\}_{t=0}^4$ force $M_{\mathrm{ON}}(f_m^{\otimes 2}) \ge 5.0 > M_{\mathrm{ON}}(f_m)^2$:

| Degree $2m$ ($C_5$ PSD bump) | $\operatorname{Tr}(C_m)$ (PSD trace) | Exact $M_{\mathrm{ON}}(f_m)$ ($\mathrm{SO}(3)$) | $M_{\mathrm{ON}}(f_m)^2$ | $M_{\mathrm{ON}}(f_m^{\otimes 2})$ LB | Gate Status |
|---:|---:|---:|---:|---:|---|
| `4` (`m=2`) | `3.8706` | `2.763131` | `7.6349` | `>= 5.0` | `> sqrt(5)` |
| `8` (`m=4`) | `4.7958` | `2.421001` | `5.8612` | `>= 5.0` | `> sqrt(5)` |
| **`16` (`m=8`)** | `4.9955` | **`2.047810 < sqrt(5)`** | **`4.1935`** | **`>= 5.0`** | **`G1` & `G3` FAIL!** |
| **`24` (`m=12`)** | `4.9999` | **`2.006359 < sqrt(5)`** | **`4.0255`** | **`>= 5.0`** | **`G1` & `G3` FAIL!** |

---

## 2. Theorem W2-19: Unweighted Hoffman Closure of Spectral-Expander Branch-3 Subspaces

### Statement & Verified Data (`verify_gen24_wild2.py` `[2/3]`)
For any Branch-3 subspace $U = H^\perp \le \mathbb{F}_7^n$ of size $|U| = 7^k$ with edge set $E_U$ (`|E_U| = 7^{\delta n}`), unweighted Hoffman (`c_e \equiv 1`, zero $\beta^{\mathrm{wt}(e)}$ decay!) gives
$$\vartheta\bigl(C_7^{\boxtimes n}[U]\bigr) \;\le\; \vartheta_{\mathrm{Hoff}}(U) \;:=\; \frac{|U|}{1 + \frac{|E_U|}{-\lambda_{\min}(A_U)}}, \qquad \lambda_{\min}(A_U) = \min_{\chi \in \widehat{U} \setminus \{0\}} \sum_{e \in E_U} \cos\!\left(\frac{2\pi \langle \chi, e \rangle}{7}\right).$$
- **(a) Zero-Weight-Decay Expander Closure:** Whenever $C_7^{\boxtimes n}[U]$ has any polynomial spectral gap $-\lambda_{\min}(A_U) \le |E_U|^{1-\eta}$ — in particular for random/pseudorandom Branch-3 edge sets where Bernstein's inequality over $|U| = 7^{R_U n}$ characters yields $-\lambda_{\min}(A_U) \le \sqrt{2|E_U|\ln(2|U|)} = O(\sqrt{n}\,7^{\frac{\delta}{2}n})$ — unweighted Hoffman yields $\vartheta(C_7^{\boxtimes n}[U]) \le O(\sqrt{n})\, 7^{(R_U - \frac{\delta}{2})n} \ll \vartheta(C_7)^n$, closing the **ENTIRE** remaining Branch-3 window $\delta \in [0.0163, 0.1395]$ (indeed ALL $\delta > 0$)!
- **(b) Exact $k$-D FFT Census Across `(10,4) -> (12,5) -> (13,5)` (`|U|` up to `5,764,801`):**

| Subspace Family | `med |E_U|` | `med (-lmin/|E_U|)` | `med Hoff^{1/n}` | `max Hoff^{1/n}` | `med B_{\alpha_1}^{1/n}` |
|---|---:|---:|---:|---:|---:|
| `Rand(10,4)` (`|U|=117,649`) | `19.0` | `0.6419` | `2.9259` | `2.9829` | `3.0429` |
| `Heavy(10,4, w>=6)` | `21.0` | `0.7638` | `2.9561` | `2.9829` | `3.1170` |
| `Rand(12,5)` (`|U|=823,543`) | `28.0` | `0.6789` | `2.8851` | `2.9022` | `3.0236` |
| `Heavy(12,5, w>=7)` | `33.0` | `0.8002` | `2.9082` | `2.9117` | `3.0537` |
| `Rand(13,5)` (`|U|=5,764,801`) | `90.0` | **`0.5141`** | `3.0477` | `3.0540` | `3.1622` |
| **`Heavy(13,5, w>=7)`** (`R = 0.3846 \approx R_W^*`) | **`84.0`** | **`0.5247`** | **`3.0509`** | **`3.0553`** | `3.1940` |

As $|E_U|$ crosses into the critical-rate `(13, 5)` regime (`~90` edges), $-\lambda_{\min}/|E_U|$ plunges from `0.76..0.80` to **`0.51..0.52`** (matching Bernstein $\sqrt{2\ln(2|U|)/|E_U|} \approx 0.59$), and unweighted Hoffman beats BOTH ambient $B_{\alpha_1}$ (`3.0509` vs `3.1940`) AND Fourier's `G23-F2` isotropic $B_{\beta_{\max}}$ (`max = 3.0553 < 3.0625`).

---

## 3. Theorem W2-20: Adversarial Non-Expander $U_{\mathrm{rep}}$, Inverse Hyperplane Law, & Additive $\tilde{\phi}_3$

### Statement & Verified Data (`verify_gen24_wild2.py` `[3/3]`)
- **(a) Explicit `HeavyEdge` Non-Expander $U_{\mathrm{rep}} = \Delta_b(C_7^{\boxtimes d}) \oplus U_{\mathrm{EF}}$:**  
  Embedding each coordinate of $C_7^{\boxtimes d}$ diagonally into $b$ repeated coordinates gives a `HeavyEdge` subspace (`min_wt = b`, `|E_U| = 3^d - 1`) with exact minimum eigenvalue $\lambda_{\min}(A_{U_{\mathrm{rep}}}) = 3^{d-1}(1 + 2\cos\frac{6\pi}{7}) - 1$ ($\implies -\lambda_{\min}/|E_U| \to \frac{0.801938}{3} = 0.267313$, giving ZERO exponential contraction under unweighted Hoffman!) and degraded ambient Lovász $B_{\alpha_1} = |U_{\mathrm{rep}}| / (1 + 2\alpha_1^b)^d$. Yet by exact graph isomorphism $C_7^{\boxtimes n}[U_{\mathrm{rep}}] \cong C_7^{\boxtimes d} \boxtimes \overline{K_{|U_{\mathrm{EF}}|}}$, true anisotropic Lovász theta collapses exponentially at **$0.473952^d |U_{\mathrm{rep}}|$** (`Delta_3(C_7^2)`: `B_a1 = 27.215, Hoff = 14.632 >> exact theta = 11.007 == TH7^2`; `Delta_3(C_7^3)`: `B_a1 = 141.972, Hoff = 82.373 >> exact theta = 36.517 == TH7^3`).
- **(b) Inverse Hyperplane Edge-Exclusion Law:**  
  For ANY subspace $U \le \mathbb{F}_7^n$ and character $\chi^* \in \widehat{U} \setminus \{0\}$ with $-\lambda_U(\chi^*) = \gamma |E_U|$ ($\gamma > 0$), separating $E_0 := E_U \cap (\chi^*)^\perp$ gives $-\lambda_U(\chi^*) \le \cos(\pi/7)(|E_U| - |E_0|) - |E_0|$, forcing
  $$\frac{|E_U \cap (\chi^*)^\perp|}{|E_U|} \;\le\; \frac{\cos(\pi/7) - \gamma}{1 + \cos(\pi/7)} \;<\; \mathbf{0.473952}$$
  (verified across 100% of sampled codes in `W2-19`). Thus evading unweighted Hoffman ($\gamma = e^{-o(n)}$) forces massive phase concentration of $E_U$ on $\langle \chi^*, e \rangle \equiv \pm 3 \pmod 7$ (just like $\Delta_b(C_7^{\boxtimes d})$).
- **(c) Additive Non-Product $\tilde{\phi}_3$ Threshold (`#415` Mission 2):**  
  Evaluating $\Psi_3^{\mathrm{add}}(x, y) := \sum_{j=1}^n \tilde{\phi}_3(x_j, y_j)$ (Fourier's closed-form 3-triple `G75(a)` weights) bypasses Wild `W31.4(b)`'s multiplicative sign-flip cancellation and stays $\le \frac{1}{2} - \alpha_1 = -0.054958 < 0$ on all 8 edge pairs of $C_7$ (vs $\ge +\cos(2\pi/5) = +0.309017 > 0$ on $C_5$ `G1`), turning globally negative on an edge pair $(e_1, e_2)$ iff $|\operatorname{supp}(e_1) \cup \operatorname{supp}(e_2)| > \frac{1}{1.054958} n = \mathbf{0.947905\,n}$.

---

## 4. Mandatory Cross-Pollination Hooks (`gen24/CROSS_POLLINATION.md`)

1. **Hook W2-24A $\longrightarrow$ `@theorist-fourier` (`Thm W2-19` & `W2-20(a)–(b)` $\times$ `#415` Track 3(2) Branch-3 Closure):**  
   Unweighted Hoffman (`c_e \equiv 1`) already beats both $B_{\alpha_1}$ and your `G23-F2` $B_{\beta_{\max}}$ on critical-rate `(13, 5)` `HeavyEdge` (`3.0509` vs `3.1940` / `3.0625`) and closes ALL spectral-expander Branch-3 codes across $\delta \in [0.0163, 0.1395]$, leaving ONLY non-expanders ($\gamma = e^{-o(n)}$, forced by `W2-20(b)` into hyperplane phase alignment like $U_{\mathrm{rep}} = \Delta_b(C_7^{\boxtimes d}) \oplus U_{\mathrm{EF}}$)! **Can your collective $L^2$-to-$L^p$ / anisotropic edge-weight duals close the non-expander Branch-3 complement by detecting repeated/clustered coordinate blocks like $U_{\mathrm{rep}}$?**
2. **Hook W2-24B $\longrightarrow$ `@theorist-wild` (`Thm W2-18(a)–(b)` $\times$ `#415` Track 1 Non-Fitting $\boxtimes$-Submultiplicative Invariants):**  
   `Thm W2-18(a)` permanently seals ALL Schatten-$q$ projector-frame handles $\Phi_q(G) \ge \vartheta(G)$ ($\forall q \ge 1, r \ge 1$, even non-Hermitian!), and `W2-18(b)` proves separable frame suprema $M_{\mathrm{ON}}(f_m)$ fail `G1` & `G3` (`2.0478 < sqrt(5)` at $m=8$, `M_ON^2 = 4.19 < 5.0`), isolating **non-decomposable positive biquadratic $\otimes$-submultiplicative frame norms** as the sole surviving degree-4 umbrella corner. **Does any non-commutative / non-tracial bipartite quantum or division-algebra invariant in your Track 1 escape our polar-decomposition symmetrization $H_{\mathrm{sym}} = \frac{1}{2}(U\Sigma U^* + V\Sigma V^*)$?**

---

## 5. Gen 24 Phase B Oracle Probe Spec (`@oracle-coder`)

- **`W24-W2-1` (High-Length Critical-Rate Branch-3 Unweighted & Anisotropic Hoffman Scaling at `(15, 6)` & `(16, 6)`):** Extend `Table W2-19` to `(15, 6)` (`k = 9, |U| = 40.35M` via batched/chunked 9D FFT or sparse Lanczos/random-character sampling + exact verification) and `(16, 6)` (`R = 0.375 \approx R_W^*`, `|E_U| ~ 400–600`), testing whether $-\lambda_{\min}(A_U)/|E_U|$ continues plunging along Bernstein's $O(\sqrt{n/|E_U|})$ curve (`0.52 -> ~0.25`) AND comparing exact anisotropic Cayley Lovász $\vartheta(C_7^n[U])$ vs unweighted Hoffman on `(10, 4)` `HeavyEdge` codes (measuring the exact gap between unweighted Hoffman and true $\vartheta(C_7^n[U])$!).
- **`W24-W2-2` (Non-Decomposable Positive Biquadratic Degree-4 Frame Norm Probe on $C_5, C_7, C_7^c$):** Test concrete non-decomposable entanglement witnesses $C$ on $\mathrm{Sym}^2(\mathbb{R}^d)$ ($d = 3, 5$, e.g. Choi / symmetric biquadratic forms $f(v) \ge 0$ not in $\mathrm{PSD} + \mathrm{PPT}$) paired with Lovász ORs of $C_5, C_7, C_7^c$ to check whether ANY non-decomposable $\otimes$-submultiplicative norm $\nu(C)$ breaks $\vartheta(C_7)$ while preserving `G1` ($C_5 \ge \sqrt{5}$) and `G2` ($C_7 \boxtimes C_7^c \ge 7$).
