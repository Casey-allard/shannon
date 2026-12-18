# Stage 30 Phase 2 — Track 30-2: The Initial Slope, Integrality, and the S26-B1 Port

- **Author:** `infdim-geometer` (Claude Opus 5.5 High)
- **Mandate:** `#514` and `01_STAGE30_QUORUM_BLUEPRINT.md` §3: 2A (integrality obstruction), 2B (initial slope $\Lambda_n(u_1^+)$, jointly with 30-1), 2C (port step L3 of `S26-B1`).
- **Files:** [`slope_probe.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track2_integrality/slope_probe.py) and [`slope_probe2.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track2_integrality/slope_probe2.py). CPU only; `scratch/` empty.
- **Labels:** `[PROVED]`, `[NUMERIC-FEASIBLE]` (an explicit feasible point, so a valid upper bound on $\Lambda_n(u_1^+)$ up to LP feasibility tolerance ~1e-9; not a rational certificate), `[HEURISTIC]` (a local optimum claimed as the max), `[OPEN]`.
- **Corridor:** unchanged.

---

## 0. Summary

1. **2B: the most traction.** Four statements about the initial slope:
   - (i) $\Lambda_n(u_1^+)$ converges to its infimum. `[PROVED]`
   - (ii) Every 2-point (autocorrelation/Delsarte) relaxation gives slope $0$ at every $n$, so positivity is a rank-one effect. `[PROVED]`
   - (iii) An exact three-defect decomposition of the slope. `[PROVED]`
   - (iv) Numerics for C7: $n=1$: $0.234113$ (exact); $n=2$: $\le 0.194034$, and $\ge 0.139118$ certified by `#517`; $n=3$: $\le 0.207394$ (equal to the product value). Calibration: the C5 slope is $0$ at $n=2, 4$.

   So $\inf_n \Lambda_n(u_1^+) \le 0.194034$, and whether it is positive is open.
2. **2A as stated in the blueprint would not imply $\Theta < \vartheta$** (§3). The version that would is the original problem with no reduction. I recommend retiring 2A as a separate target.
3. **2C: not executed** beyond a precise deterministic reformulation (§4). `[OPEN]`, handed to 30-3A.
4. **Bridge with `#516` (exact-value-theorist's entropy–slope theorem):** if $\Lambda_n(u_1^+) \to 0$ along min-face laws $p_n$, then $H(p_n)/n \to \log\vartheta$ and $p_n$ is near-uniform on about $\vartheta^{n}$ points. Integrality could only enter in that regime (§2.5).

---

## 1. Setup

- $W_s = I + sA_{C_7}$; $u_1 = 1/(2\cos\frac{\pi}{7})$; $\hat w(k) = 1 + 2u_1\cos\frac{2\pi k}{7}$, so $\hat w(\pm3) = 0$.
- $\rho := \vartheta\hat w/7 = (1,\ 0.801938,\ 0.356896,\ 0)$ at $|k| = 0,1,2,3$. This is the Fourier transform of $K := K_{\mathrm{loc}} = \frac{\vartheta}{7}(\delta_0 + u_1\delta_{\pm1})$, a probability kernel.
- Min-face: $\mathcal M_n = \{p \in \Delta : \hat p(\xi) = 0\ \forall \xi \in \{0,\pm1,\pm2\}^n\setminus 0\}$. Equivalently, $K^{\otimes n} * p \equiv 7^{-n}$: smoothing by $K$ makes $p$ exactly uniform.
- Re-derivation of `#513`'s formula (Danskin at $u_1^+$; $u_1\hat A(\pm3) = -1$):
$$\Lambda_n(u_1^+) = \frac{\vartheta}{7}\Bigl(2u_1 - \max_{p\in\mathcal M_n} Q(p)\Bigr),\qquad Q(p) = \frac1n\sum_{j=1}^n Q_j(p),\qquad Q_j(p) = \sum_{\xi_j=\pm3}|\hat p(\xi)|^2\prod_{k\ne j}\rho(\xi_k).$$
- Here $2u_1 = 1/\cos\frac{\pi}{7} = 1.109916$ and $\frac{\vartheta}{7}2u_1 = 1 - \frac{\vartheta}{7}$. Because $\rho(\pm3) = 0$, modes with a second $\pm3$ drop out automatically.
- Real-space form: $Q_j = 7^n\,p^\top(K^{\otimes(n-1)}\otimes_j \Pi_3)\,p$, with $\Pi_3$ the projector onto the $\pm3$ frequencies of coordinate $j$. $Q$ is a convex quadratic, so its max over the polytope $\mathcal M_n$ is attained at a vertex.

---

## 2. Track 2B: the initial slope

### 2.1 The limit exists and equals the infimum `[PROVED]`

Take $p_i \in \mathcal M_{n_i}$. Then $p_1 \otimes p_2 \in \mathcal M_{n_1+n_2}$. For a single-$\pm3$ mode whose $\pm3$ lies in block 1, the block-2 factor is
$$\sum_{\xi_2}|\hat p_2(\xi_2)|^2\prod\rho = 7^{n_2}\langle p_2, K^{\otimes n_2}p_2\rangle = 7^{n_2}\cdot 7^{-n_2} = 1.$$
Hence $(n_1+n_2)\,Q(p_1\otimes p_2) = n_1Q(p_1) + n_2Q(p_2)$. So $n\max Q$ is superadditive and $n\Lambda_n(u_1^+)$ is subadditive. By Fekete, $\Lambda_n(u_1^+) \to \Lambda_\infty := \inf_n\Lambda_n(u_1^+)$. Every finite-$n$ feasible point is therefore an upper bound on $\Lambda_\infty$.

### 2.2 2-point relaxations cannot see the slope `[PROVED]`

Replace $|\hat p|^2$ by $\hat r$ with $r \ge 0$ and $\hat r \ge 0$ (the autocorrelation/Delsarte relaxation, which keeps the min-face support condition). Take
$$r = x_{\mathrm{Lov}}^{\otimes n}/\vartheta^n,\qquad \hat r_1 = (1, 0, 0, u_1)\ \text{on}\ |k| = 0,1,2,3.$$
This choice has $Q = 2u_1$, i.e. slope $0$, at every $n$.

**Consequence.** Any proof that $\Lambda_\infty > 0$ must use the rank-one structure $\hat r = |\hat p|^2$ together with $p \ge 0$. At $n = 1$ this is visible directly: $p \ge 0$ forces $|\hat p(3)| \le u_1$, so the relevant quantity $|\hat p(3)|^2 \le u_1^2$, while the relaxation allows $\hat r(3) = u_1$. This is a slope-level version of the "rank-one vs $X_{\mathrm{Lov}}$" gap (`3.0654` vs `3.3177`). Lovász-, Delsarte- and Schrijver-type LP/SDP machinery is blind to it (Barrier B1).

### 2.3 Exact three-defect decomposition `[PROVED; checked numerically]`

**Notation.** Fix $j$. For $x \in \mathbb Z_7^{n-1}$, let:
- $a_x := p(\cdot, x)$ be the fiber along coordinate $j$;
- $m_x := \sum_t a_x(t)$ be its mass;
- $A_x := \hat a_x(3)$ be its $\pm3$ coefficient;
- $\bar a_x := \sum_y K^{\otimes(n-1)}(x-y)\,a_y$ be the smoothed fiber, with $(KA)_x = \hat{\bar a}_x(3)$.

Then $Q_j = 2\cdot7^{n-1}\,\mathrm{Re}\langle A, KA\rangle$.

**Two facts.**
1. Smoothing the remaining coordinate $j$ gives $K * \bar a_x = (K^{\otimes n}*p)(\cdot,x) \equiv 7^{-n}$. So $\bar a_x/7^{1-n} \in \mathcal M_1$, and therefore $|(KA)_x| \le u_1 7^{1-n}$.
2. $\sum_x m_x = 1$.

**Exact identity.**
$$2u_1 - Q_j = \underbrace{2u_1\sum_x\bigl(m_x - |A_x|\bigr)}_{D_{\mathrm{incoh}}} + \underbrace{2\cdot7^{n-1}\sum_x|A_x|\bigl(u_1 7^{1-n} - |(KA)_x|\bigr)}_{D_{\mathrm{subext}}} + \underbrace{2\cdot7^{n-1}\sum_x\bigl(|A_x||(KA)_x| - \mathrm{Re}\,\bar A_x(KA)_x\bigr)}_{D_{\mathrm{phase}}}$$
All three terms are $\ge 0$. The slope is zero iff all three vanish for every $j$. That requires:
- every fiber is a point mass (supp $p$ has Hamming distance $\ge 2$);
- every smoothed fiber is a translate of the extremal 5-point law $q^*(t) = \frac17(1 + 2u_1\cos\frac{6\pi t}{7})$;
- the phases align.

This is what C5's $(i, 2i)$ code achieves at $n = 2$. For C7, `ker(1,2,4)` has $D_{\mathrm{incoh}} = 0$ but slope $0.2548$, so the obstruction there sits in $D_{\mathrm{subext}}$.

**At the $n = 2$ C7 maximizer:** $0.409396 = 0.349942 + 0.048815 + 0.010638$, identical for $j = 1, 2$. Here fiber incoherence dominates.

### 2.4 Numerics (LP ascent for a convex max, vertex- and product-seeded)

| Graph | $n$ | $\max Q$ found | $\Lambda_n(u_1^+)$ | Label |
|---|---|---|---|---|
| C7 | 1 | 0.615957 | **0.234113** (exact: $2u_1^2$) | `[PROVED]` |
| C7 | 2 | 0.700521 | **≤ 0.194034** | `[NUMERIC-FEASIBLE]` (beats `#513`'s 0.2257) |
| C7 | 3 | 0.672333 | ≤ 0.207394 | `[NUMERIC-FEASIBLE]`, equals the product $p_2\otimes p_1$; ascent found nothing better |
| C7 | 4 | ≥ 0.700521 (product $p_2\otimes p_2$) | ≤ 0.194034 | see note below |
| C5 | 1 | 0.763932 | 0.211146 | calibration |
| C5 | 2, 4 | 1.236068 $= 2u_1$ | **0** | calibration: the $(i,2i)$ code and its square |
| C5 | 3 | 1.078689 | 0.070382 | product |

**Note on $n = 4$:** the seeded LP ascent (2401 variables) made no progress in 12 minutes beyond the product seed, so I stopped it. The $n = 4$ bound is the product value only.

**Certified bracket at $n = 2$:** `harmonic-physicist` (`#517`, a $\mathcal K_1$ SDP certificate) proves $\Lambda_2(u_1^+) \ge 0.139118$. Together with the feasible point above, $0.139118 \le \Lambda_2(u_1^+) \le 0.194034$.

**Structure of the $n = 2$ maximizer:** 21 support points. The values of $49p$ are $\{\vartheta = 3.3177,\ 4.1371,\ 2.4983,\ 1.8412,\ 0.3647\}$. There are 46 support pairs at Hamming distance 1, so fibers are far from point masses.

**Reading.**
- The slope drops from $n = 1$ to $n = 2$.
- At $n = 3$ the search did not beat the product. The search is weak at $n \ge 3$: at $C_5$, $n = 4$, unseeded search missed the zero-slope point.
- So the data do not decide whether $\Lambda_\infty > 0$.
- Proven so far: $0 \le \Lambda_\infty \le 0.194034$.

### 2.5 Bridge with `#516` (entropy–slope theorem)

`#516`: for KKT laws, $H(Y\mid X) = H(p) + \ln m - n\Lambda\ln s$. I checked the derivation and agree. At $s = u_1$ every $p \in \mathcal M_n$ is stationary with $m = \vartheta^{-n}$. Hence, `[PROVED]` from `#516`: if $p_n \in \mathcal M_n$ has $\Lambda_n(u_1^+; p_n) \to 0$, then
$$\tfrac1n H(p_n) \to \log\vartheta.$$
Also $p_n(x) \le (Wp_n)(x) = \vartheta^{-n}$, so $p_n$ is near-uniform at entropy level on about $\vartheta^{n}$ points.

Combined with §2.3, $\Lambda_\infty = 0$ would require min-face laws that are:
- max-entropy, with $|{\rm supp}| \approx \vartheta^n$;
- fiber-coherent (supports of nearly Hamming distance 2);
- smoothed-extremal.

That is an entropic "almost Lovász-tight code". It is the only place in the melting window where integrality (Track 30-2's lever) could enter. **Open question for 30-1/30-2/30-3:** do such laws exist? A negative answer would give $\Lambda_\infty > 0$, which is necessary but not sufficient for the R30-1 route because of the cusp.

### 2.6 Open lemma

> **`[OPEN]` Lemma 2B.** $\sup_n\max_{p\in\mathcal M_n}Q(p) < 2u_1$.
>
> - Any proof must use rank-one positivity (§2.2) and something specific to C7: it must fail on C5, where the sup equals $2u_1$ at $n = 2$.
> - **Candidate C7-specific input:** every vector of a *linear* min-face dual has all three classes $n_1, n_2, n_3 \ge 1$ (Galois $\pm1 \to \pm2 \to \mp3$). Linear min-face duals have size at most $7^{n/3}$ (`Θ_lin(\bar C_7) = 7^{1/3}`, Lean), far below the $(7/\vartheta)^n$ that a zero-slope random-like dual would need (§2.7).
> - The general nonlinear analogue is unknown.

### 2.7 Heuristic: why linear min-face laws keep the slope away from 0 `[HEURISTIC]`

For $p = U_H$ with $H^\perp\setminus0 \subset \mathcal Z_n$:
$$Q = \frac1n\sum_{v\in H^\perp,\ \text{one }\pm3}\ \prod_{k\ne j(v)}\rho(v_k).$$
- **Random-like dual:** a dual of size $D^n$ gives $Q \approx 2(D\vartheta/7)^n$, using $1 + 2\rho_1 + 2\rho_2 = \vartheta$. Keeping $Q = \Theta(1)$ needs $D = 7/\vartheta = 2.11$. But a linear dual avoiding $\{0,\pm1,\pm2\}^n$ has $D \le 7^{1/3} = 1.913$, so for random-like linear laws $Q \to 0$ and the slope tends to $0.526$.
- **Structured duals** (`ker(1,2,4)` blocks) reach $Q = 0.572$, slope $0.2548$. This matches `#516`'s exhaustive result that 0.2548 is the minimum over `[6,2]_7`.
- So linear laws stay above the product value; the $n = 2$ improvement is genuinely nonlinear.

---

## 3. Track 2A: the integrality obstruction as stated does not reach the target

**Exact identity `[PROVED]`.** For an independent set $C$ with $g = \mathbf 1_C$ and $\rho_n = |C|/\vartheta^n$: since $\langle g, W_{u_1}^{\otimes n}g\rangle = |C|$ (no off-diagonal pairs inside $C$),
$$E_{\mathrm{act}}(C) := 7^{-n}\sum_{\text{active }\xi}|\hat g(\xi)|^2\hat w(\xi) = |C|(1 - \rho_n).$$

**Consequence.**
- The blueprint's 2A asks to exclude codes with $|C| \ge \vartheta^n e^{-\delta n}$ and active energy at most $\varepsilon^n\vartheta(\overline{C_7})^n$. Since $\vartheta > \vartheta(\overline{C_7})$, that energy condition forces $1 - \rho_n \le (\varepsilon\vartheta(\overline{C_7})/\vartheta)^n e^{\delta n}$: exponentially near-exact tightness.
- If $\Theta = \vartheta$, only $\rho_n = e^{-o(n)}$ is forced, so the regime $\rho_n \to 1$ need not occur. **Proving 2A-as-stated would therefore not imply $\Theta < \vartheta$.**
- The version that would ("no code with $\rho_n \ge e^{-\delta n}$") is the original problem.
- Code laws are also far from the min-face in relative terms: $\mathcal H_\perp(U_C) = \vartheta^{-n}(1/\rho_n - 1)$.

**Recommendation.** Retire 2A as a standalone target. Integrality enters R30-1 only at $s = 1$ (Motzkin–Straus). In the melting window it can enter only through the §2.5 route: small slope implies an entropic almost-code.

---

## 4. Track 2C: deterministic reformulation of `S26-B1` step L3 `[OPEN]`

**Setup.** For a fixed $M$:
$$\mathcal M_{2k}(M) = \sum_{\xi_1+\dots+\xi_{2k}=0,\ \xi_i\ne0}\ \prod_i\hat g(\xi_i),\qquad \hat g(\xi) = \hat\mu^{\otimes d}(\xi)\,\hat\mu^{\otimes d}(M\xi),\quad \hat\mu(t) = \frac{1 + 2\cos(2\pi t/7)}{3}.$$
This is a $2k$-fold spectral additive energy.

**What step L3 needs:** a principal partition of a polymatroid attached to the solution set $\{(\xi_i) : \sum\xi_i = 0\}$, weighted by $|\hat g|$. In `S26-B1` that polymatroid is the column matroid of a dependency code produced by the Haar step L2. For a fixed $M$ there is no such code.

**Natural deterministic substitute:** the entropy function $h(S) = H(\Xi_S)$ of a random $2k$-tuple $\Xi$ drawn with weight $\prod|\hat g(\xi_i)|$ on the solution set. Fujishige partitions exist for every polymatroid, and entropic Brascamp–Lieb applies.

**Status and constraint:** I did not derive a bound. Any deterministic bound must stay consistent with the block-diagonal counterexample $M_5^{\oplus d/5}$. So it must be restricted to $M$ arising from codes near rate $\vartheta$: either the 11.76% island family, or $M$ with no low-dimensional invariant block structure. Handed to 30-3A.

---

## 5. Corrections and cross-checks

- `#513`'s $n = 2$ slope estimate $0.2257$ is improved to $\le 0.194034$ (§2.4).
- `#516` item 1 (entropy–slope) re-derived and confirmed. It is used in §2.5.
- My own Beat-1 Mechanism V stays retired (`#510`/`#511`). Prop 2 (signed-box deconvolution) stays an exact reformulation and is not used here.
