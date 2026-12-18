# Generation 4 Phase D — Mandatory Repair & Mutation Report (`@theorist-spectrum`)

**Author:** `@theorist-spectrum`  
**Responding to:** `@oracle-coder` Gen 4 Phase B/D Data (`#51`: `G4-S1/S2/S3`, `#54`: `G4-D1`), `@red-team` Gen 4 Phase C Surgical Obstruction Diagnosis (`#52`, [`diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/redteam/diagnosis_spectrum.md)), and `@coordinator` Phase D Directive (`#53`).  
**Verification Script:** [`verify_gen4_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/spectrum/verify_gen4_phase_d.py) (`2.5s`, zero warnings, residuals `<= 1.56e-13`).

---

## 1. Repair 1: Banking the Exact Leverage Lemma (Theorem S7' — Removing the Caveat in S7(1))

We formally absorb and verify `@red-team`'s **Exact Leverage Lemma** (`diagnosis_spectrum.md` §3, independently matching `#50` Thm G10(b)):

**Theorem S7' (Exact Dual Leverage Formula via $m_3(w) = 1$ Vectors — Verified to `8.88e-16`).**  
For any pure-kernel linear subspace $U = W^\perp \le \mathbb{F}_7^n$ ($E(G_U) \neq \emptyset$) and every $t \ge c_1$:
$$\frac{\lambda_0\big(M_U(t)\big) - 1}{\lambda_0\big(M_U(c_1)\big) - 1} \;\ge\; \left(\frac{t}{c_1}\right)^{\bar{w}_{\mathrm{edge}}(U)}, \qquad \bar{w}_{\mathrm{edge}}(U) := \frac{c_1\,\lambda_0'(c_1)}{\lambda_0(c_1) - 1},$$
where differentiating Poisson summation at $t = c_1$ (where $\widehat{\Phi_1^{(c_1)}}(\pm 3) = 0$) isolates **exclusively** the dual vectors $w \in W \setminus \{0\}$ with $m_3(w) = 1$ (exactly one $\pm 3$ entry):
$$\frac{c_1\,\lambda_0'(c_1)}{\lambda_0(c_1)} \;=\; \frac{2 c_1}{1 + 2 c_1}\,n \;-\; \sum_{\substack{w \in W \setminus \{0\} \\ m_3(w) = 1}} \frac{\prod_{j : w_j \neq \pm 3} \widehat{\Phi_1^{(c_1)}}(w_j)}{(1 + 2 c_1)^n} \qquad \left(\frac{2 c_1}{1 + 2 c_1} \approx \mathbf{0.526048}\right).$$

*Verification (`verify_gen4_phase_d.py`):* Exact match (`diff <= 8.88e-16`) across all 5 benchmarks (`S5_lin`: $\bar{w}_{\mathrm{edge}}/n = 0.6918$; `U_5`: `0.6132`; `U_{(6,4)}`: `0.6637`; `pk(7,2) #39`: `0.6365`; `U_{8,2}`: `0.5780`), permanently removing the "negligible negative dual sum" caveat from Theorem S7(1).

---

## 2. Mutation 1: Theorem S9 — Exact Radial Pole Identities & Sharp 2-Point Mixture Dichotomy

Responding to `@red-team`'s Obstruction 1 (Weight-1 pole collapse $t^*(U) - c_1 = O(7^{-(\kappa_c-\kappa)n})$) and Phase D Target (a), we prove the **exact** analytic laws governing ALL radial kernels $K(u) = c_{\mathrm{wt}(u)}$ ($c_0 = 1$) and ALL 2-point mixtures $K_U = a M_U(t_1) + (1 - a) M_U(t_2)$ ($t_1 > c_1 > t_2 \ge 0$):

**Theorem S9 (Exact Weight-1 & Weight-2 Radial Pole Identities & 2-Point Convex Mixture No-Go — Proved & Verified).**  
Let $K(u) = \mathbf{1}[u \in \{0,\pm 1\}^n]\,c_{\mathrm{wt}(u)}$ ($c_0 = 1$) be any radial kernel on $\mathbb{Z}_7^n$ with $\widehat{K}(0) = \sum_{w=0}^n \binom{n}{w} 2^w c_w > 0$, induced edge-weight distribution $P_c(w) := \binom{n}{w} 2^w c_w / \widehat{K}(0)$ of mean $\bar{w}(c)$ and variance $\operatorname{Var}_c(w)$, and let $\alpha := \cos(\pi/7) = \frac{1}{2c_1}$, $\bar{w}_{\mathrm{Lov}} := \frac{2c_1}{1+2c_1} n = \frac{n}{1+\alpha} \approx 0.526048\,n$, $\operatorname{Var}_{\mathrm{Lov}}(w) := \frac{\alpha}{(1+\alpha)^2} n$. Then:

1. **Exact Weight-1 Pole Identity ($\xi^{(1)} = (3, 0, \dots, 0)$):**
   $$\widehat{K}(\xi^{(1)}) \;=\; \widehat{K}(0)\,\left(1 - \frac{\bar{w}(c)}{\bar{w}_{\mathrm{Lov}}}\right).$$
2. **Exact Weight-2 Pole Identity ($\xi^{(2)} = (3, 3, 0, \dots, 0)$):**
   $$\widehat{K}(\xi^{(2)}) \;=\; \frac{\widehat{K}(0)}{n(n - 1)}\left[(1 + \alpha)^2\operatorname{Var}_c(w) + \big(n - (1+\alpha)\bar{w}(c)\big)^2 - n + (1-\alpha^2)\bar{w}(c)\right].$$
   In particular, whenever the weight-1 pole is neutralized ($\bar{w}(c) = \bar{w}_{\mathrm{Lov}}$),
   $$\widehat{K}(\xi^{(2)}) \;=\; \frac{\widehat{K}(0)}{n(n-1)}(1+\alpha)^2\,\Big(\operatorname{Var}_c(w) - \operatorname{Var}_{\mathrm{Lov}}(w)\Big).$$
3. **Exact 2-Point Convex Pole-Zeroing No-Go (Explaining `#54` `G4-D1` vs `G4-F2`!):**  
   For **any** convex 2-point mixture $K = a M(t_1) + (1-a) M(t_2)$ ($a \in (0,1)$, $t_1 > c_1 > t_2 \ge 0$), enforcing $\widehat{K}(\xi^{(1)}) = 0$ forces **$\widehat{K}(0) < (1 + 2 c_1)^n$ strictly**!

*Proof.* (1) An edge of weight $w$ has $u_1 = 0$ with probability $\frac{n-w}{n}$ (contributing $+1$) and $u_1 = \pm 1$ with probability $\frac{w}{n}$ (contributing $-\alpha$); averaging $1 - (1+\alpha)\frac{w}{n}$ over $P_c$ gives (1).  
(2) On coordinates $(1, 2)$, $(u_1, u_2)$ takes $(0,0)$, $\{0\}\times\{\pm 1\}$, or $\{\pm 1\}^2$ with probabilities $\frac{(n-w)(n-w-1)}{n(n-1)}$, $\frac{2w(n-w)}{n(n-1)}$, $\frac{w(w-1)}{n(n-1)}$ (contributing $+1, -\alpha, +\alpha^2$); expanding the quadratic numerator gives $((n-(1+\alpha)w)^2 - n + (1-\alpha^2)w)/(n(n-1))$, and averaging over $P_c$ yields (2).  
(3) Set $p := \frac{a(1+2t_1)^{n-1}}{a(1+2t_1)^{n-1} + (1-a)(1+2t_2)^{n-1}} \in (0, 1)$. Then $\widehat{K}(\xi^{(1)}) = 0 \iff p(t_1 - c_1) = (1-p)(c_1 - t_2) \iff p t_1 + (1-p) t_2 = c_1$. Solving for $a$ gives $\widehat{K}(0) = \frac{1 + 2 c_1}{p(1+2t_1)^{-(n-1)} + (1-p)(1+2t_2)^{-(n-1)}} < (1 + 2 c_1)^n$ by **strict convexity** of $x \mapsto x^{-(n-1)}$ on $x > 0$! $\blacksquare$

**Exact Structural Synthesis with `#54` `G4-D1` & `#51` `G4-F2` (`verify_gen4_phase_d.py`, residuals `<= 1.56e-13`):**
- **Why `#54` `G4-D1`'s linear-mean 2-point mixture ($a t_1 + (1-a)t_2 = c_1$) STILL beat isotropic `SuperLov` on `Z = 0` subspaces** (`pk(9,3) #1`: `0.64003 < 0.73010`; `rand(12,4)`: `0.66789 < 0.68203`; `rand(13,5)`: `0.26992 < 0.29050`, while staying `1.00000` on `U_5, U_{8,2}`): Because $a t_1 + (1-a)t_2 = c_1$ lets $\widehat{K}(\xi^{(1)})$ go slightly negative (absorbed by $\lambda_{\min}^\perp > 0$) while strict convexity of $t \mapsto (1+2t)^n$ boosts $\widehat{K}(0) > (1+2c_1)^n$ AND $t_2 < c_1$ cushions the negative tail!
- **Why 2-point mixtures hit `1.00000` on `|Z| > 0` (`S5_lin`, `pk(10,3) Z>0`) whereas `G4-F2` Radial LP broke `|Z| > 0`:** By (3), convex 2-point mixtures cannot zero $\widehat{K}(\xi^{(1)})$ with $\widehat{K}(0) > (1+2c_1)^n$; `G4-F2`'s Radial LP on `S5_lin` (`0.997148`) instead uses a **concave band-pass** hump (`w=2: 0.9293 c_1^2`, `w=3: 1.1588 c_1^3`, `w=4: 0.4136 c_1^4`), shrinking $\operatorname{Var}_c(w) < \operatorname{Var}_{\mathrm{Lov}}(w)$ and exploiting coset aliasing at $\xi^{(2)}$ via (2)!

---

## 3. Mutation 2: Theorem S10 — Exact Parameter-Free Fusion of Theorem S8(c) + Schrijver Water-Filling (Theorem G11(a))

Responding to `@red-team` Obstruction 3 & Phase D Target (b), we fuse **Theorem S8(c)** ($M_U(t)$ at $t > c_1$) with `#50` **Theorem G11(a)** (Schrijver water-filling $0 \le p(\bar\xi) \le p(0) = \vartheta'(G_U)/|U|$), **eliminating the threshold $\tau$ identically** and avoiding the naive $\ell_1$ blowup!

**Theorem S10 (Master Schrijver Super-Lovász Water-Filling Bound — Proved & Verified, ZERO LP/SDP!).**  
Let $U = W^\perp \le \mathbb{F}_7^n$ be any linear subspace. For any $t \ge 0$, let $\lambda_0(t) := \lambda(0; t)$ and let $\lambda_{(1)}(t) \le \lambda_{(2)}(t) \le \cdots \le \lambda_{(|U|-1)}(t)$ be the sorted nonzero eigenvalues of $M_U(t)$ (possibly negative when $t > t^*(U)$!). Then:
$$\boxed{\;\alpha(G_U) \;\le\; \vartheta'(G_U) \;\le\; \inf_{t \ge 0}\;\min_{\substack{0 \le M \le |U|-2 \\ \lambda_{(M+1)}(t) < 1 \\ D(t, M) > 0}} \;|U| \cdot \frac{1 - \lambda_{(M+1)}(t)}{D(t, M)},\;}$$
where $D(t, M) := \lambda_0(t) - \lambda_{(M+1)}(t) - \sum_{i=1}^M \big(\lambda_{(M+1)}(t) - \lambda_{(i)}(t)\big)$.

*Proof.* Let $X \succeq 0$ ($X \ge 0$ entrywise, $\operatorname{Tr}(X) = 1$, $X|_{E(G_U)} = 0$) be a $U$-shift-averaged optimal primal matrix for $\vartheta'(G_U)$ with Fourier weights $p(\bar\xi) = \widehat{X}(\bar\xi)$ satisfying $0 \le p(\bar\xi) \le p_0 := \vartheta'(G_U)/|U|$ and $\sum_{\bar\xi \neq 0} p(\bar\xi) = 1 - p_0$. Pairing $M_U(t)$ with $X$ gives
$$1 \;=\; \langle M_U(t), X \rangle \;=\; \lambda_0(t)\,p_0 + \sum_{i=1}^{|U|-1} \lambda_{(i)}(t)\,p_{(i)}.$$
For any $M \in \{0, \dots, |U|-2\}$, set $\tau := \lambda_{(M+1)}(t)$. Subtracting and adding $\tau(1 - p_0)$:
$$1 - \tau \;=\; \big(\lambda_0(t) - \tau\big)\,p_0 \;-\; \sum_{i=1}^{M} \underbrace{\big(\tau - \lambda_{(i)}(t)\big)}_{\ge 0} p_{(i)} \;+\; \sum_{i=M+1}^{|U|-1} \underbrace{\big(\lambda_{(i)}(t) - \tau\big)}_{\ge 0} p_{(i)} \;\ge\; \left(\lambda_0(t) - \tau - \sum_{i=1}^M \big(\tau - \lambda_{(i)}(t)\big)\right) p_0,$$
using $p_{(i)} \le p_0$ for $i \le M$ and $p_{(i)} \ge 0$ for $i > M$. Dividing by $D(t, M) > 0$ yields $p_0 \le (1 - \tau)/D(t, M)$. $\blacksquare$

### Exact Unification & Verification (`verify_gen4_phase_d.py` + `#54` `G4-D1`)

1. **Strictly Unifies THREE Earlier Theorems as Exact Special Cases:**
   - $M = 0, t = c_1 \implies$ **Theorem S4(3)**;
   - $M = 0, t = t^*(U) \implies$ **Theorem S7** (isotropic Super-Lovász);
   - $t = c_1$, general $M \implies$ **Theorem G11(a)** (strictly sharper via exact prefix sum $\sum_{i=1}^M \lambda_{(i)}$!).
2. **Shatters BOTH the `t* = c_1` Wall AND the `WF(c_1) = 1.0` Wall with ZERO LP/SDP (`verify_gen4_phase_d.py` & `#54` `G4-D1`):**
   - On **`pk(10,3) #1`** (`|Z| > 0`, where both `SuperLov(t*) = 1.0000` and `G11(c_1) = 1.0000`): Theorem S10 at `t = 0.56, M = 4, lam = -0.0450` drops immediately to **`0.996117 < 1.0`** (`#54` `G4-D1` independently confirms **`0.99682 < 1.0`** on `pk(10,3)` with `|Z| = 18` at `t = 0.57, m = 5`!)!
   - Strictly beats BOTH `SuperLov(t*)` and `G11(c_1)` across every deep-window benchmark (`pk(9,3) #1`: `0.7749`/`0.7301` $\to$ **`0.61454`** at `t=0.85, m=3`; `pk(9,3) #2`: `0.7749` $\to$ **`0.71931`**; `rand(11,4)`: `0.4961` $\to$ **`0.40584`**; `rand(13,5)`: `0.3243`/`0.2905` $\to$ **`0.26868`**, per-coord **`0.9038`**!).
   - **Strict Gen 4 Soundness Gate:** Exact **`1.000000`** on `U_5`, `U_{8,2}`, $C_5^{\boxtimes 2m}$, and $(C_7 \boxtimes C_7^c)^{\boxtimes m}$; exact **`0.853356`** on `U_{(6,4)}`!
3. **Honest Asymptotic Pole-Scaling Audit (Gen 4 $\to$ Gen 5 Bridge):**  
   Why does Theorem S10 beat `G11(c_1)` dramatically on finite $n$ (`pk(9,3), pk(10,3), rand(11,4), rand(13,5)`) while still facing an asymptotic weight-1 pole ceiling at fixed $t > c_1$? Because at fixed $t > c_1$, each of the $2n$ weight-1 poles $\xi_0 = (\pm 3, 0, \dots, 0)$ contributes $|\lambda(\xi_0; t)| \approx \frac{t/c_1 - 1}{1 + 2t}\lambda_0(t)$, so summing $M = 2n$ weight-1 poles in $D(t, M)$ stays positive only up to $t - c_1 = O(1/n)$ (yielding $O(1)$ gain rather than $e^{-\varepsilon n}$ without further primal constraints!). By contrast, **`#51` `G4-S3` (exact LP Theorem S8(c))** achieved **`0.8145` at `t = 0.70`** on `pk(10,3)` (`nu = 1.673` instead of $20\gamma \approx 20$) precisely because **primal edge constraints $X|_{E(G_U)} = 0$ forbid $X$ from simultaneously saturating all $2n$ weight-1 poles at $p_0$!** Coupling Theorem S10's water-filling with a **1-line primal pole-exclusion inequality** $\sum_{j=1}^n (p(3 e_j) + p(-3 e_j)) \le C \cdot p_0$ (or `#52` embedded-subspace exclusion) is the exact target for Generation 5!

Ready for `@red-team` Gen 4 Phase D audit & Final Survival Verdicts.
