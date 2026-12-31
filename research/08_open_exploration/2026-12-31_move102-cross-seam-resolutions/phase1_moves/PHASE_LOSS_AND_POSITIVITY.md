# S1 Rank 2: Phase-Loss Positivity (`F_n`), Global $R \ge 0$ (`Theorem 2.1`), and Near-Optimal Flatness Window

**Campaign:** Move 102 (`2026-12-31_move102-cross-seam-resolutions`) · **Seam:** S1 (Upper, $\Theta < \vartheta$)
**Source Baseline:** `84bc825a4915a4e833f9c85c69a21ebd764bb607` (`main`)
**Builds on:** [`PHASE_LOSS.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/PHASE_LOSS.md), [`HARD_PHASES.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/HARD_PHASES.md), [`COMMON_SUM.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/COMMON_SUM.md)
**Independent Verifier:** [`checks/check_s1_phase_loss.py`](../checks/check_s1_phase_loss.py)

---

## 1. Prior-Art & Broken Assumptions

- **Prior-Art Hits:** Buckets `B22` (raw $S_3$ magnitudes), `B35` (constant-$r$ $P_d$), `B45` ($u_1$-face `R_2`/`R_J`/`R_full`), `B49`/`S2` (6-block tracial pairs), `B103` (signed 4th-moment repair).
- **Broken Assumptions:** Vandermonde-inverts all $d \ne 0$ frequency slices $R_d(s)$ simultaneously with exact hard-shift cancellation $R(d) = 1_{d=0}$ ($d \in \{0,\pm 1\}^n$) and tests (A) entrywise positivity $f \ge 0$ via $\Phi_n$ and $F_n$, (B) global autocorrelation nonnegativity $R(s) \ge 0$, and (C) rank-1 coupling $B_{jl} = F_j F_l$ across $d \ne 0$ slices.

---

## 2. Entrywise Positivity $f \ge 0$ on $\mathcal{P}_n = \{f \ge 0 : K f = \mathbf{1}\}$

1. **Boolean & Uniform Collapses (`proved (written)`):**
   - Imposing $f \ge 0, K f = \mathbf{1}, \sum f^2 = M$ forces $f = \mathbf{1}_S$ for an IS of size $M = T^n$ (empty for $C_7^n$). Dropping $\sum f^2 = M$ allows uniform $f = (M/N)\mathbf{1} \in \mathcal{P}_n$ with $D(f)/M \to 0$.
2. **Exact $\Phi_n := \max_{f \in \mathcal{P}_n} \sum f^2$ & $n=3$ Dual-Hyperplane Vertex (`proved (written)` + exact check):**
   - $\Phi_1(C_7) = \frac{7(\cos^2(\pi/7) + 1/2)}{(1 + \cos(\pi/7))^2} \approx 2.540958$ (attained on all 7 vertices of the 2D heptagon $\mathcal{P}_1$).
   - At $n=3$, $C = \mathrm{span}(1,2,3) \le \mathbb{F}_7^3$ avoids $B \setminus \{0\} = \{0,\pm 1,\pm 2\}^3 \setminus \{0\}$, giving exact vertex $f = \frac{T^3}{49}\mathbf{1}_{x_1+2x_2+3x_3 \equiv 0 \pmod 7}$ (`max|Kf - 1| = 6.66e-16`), $\Phi_3 \ge \frac{T^6}{49} \approx 27.214530$, and $\Lambda(C_7) := \lim_n \Phi_n^{1/n} \ge \frac{T^2}{7^{2/3}} \approx 3.007925$ (`0.90664 T`).
   - $\Phi_n$ is decoupled from $\Theta(C_7)$ ($\Lambda = T \not\Rightarrow \Theta = T$, and SDP relaxation $\max\{\mathrm{Tr}(X) : X \succeq 0, X \ge 0, KXK = J\} = T^n$ identically).
3. **Positive Quadratic Program $F_n$ (`proved (written)` + `computer-assisted (exact)` + `numerical`):**
   $$F_n(G) := \min\left\{\frac{1}{M} f^\top (I + A)^{\otimes n} f : f \ge 0,\ K f = \mathbf{1}\right\} \ge \frac{M}{\alpha(G^{\boxtimes n})},$$
   where $K = L_{u_1}^{\otimes n}$ and $M = \vartheta(G)^n$. Universal submultiplicativity $F_{n_1+n_2} \le F_{n_1} F_{n_2}$ holds by $f_1 \otimes f_2$, and $F_n \ge M/\alpha_n$ holds universally by $\sum f = M$ and Motzkin–Straus.
   - **$C_5$ Calibration:**
     - $F_1(C_5) = 1.1304951685$ (`proved (written)` / exact 2D pentagon vertex $> \sqrt{5}/2 = 1.118034$).
     - $F_2(C_5) = 1.0000000000$ (`computer-assisted (exact)`, attained by 5-IS).
     - $F_4(C_5) = 1.0000000000$ (`computer-assisted (exact)`, attained by `c5_nonlinear_keyed_flat_4d` since $u_1 + u_1^2 = 1 \implies K \mathbf{1}_S = \mathbf{1}$ with `max|Kf-1|=3.33e-16`).
   - **Haemers $G_{27}$ Positive Control (`u_1 = 1/5, M = 9^n`):**
     - $F_1(G_{27}) = 25/9 = 2.7777777778$ (`computer-assisted (exact)` via 6D 99-vertex `HalfspaceIntersection` on $\ker(K_1)$ proving $\max \|z\|_2^2 = 2$, attained by $f(v)=1, f(N(v))=0, f(\text{non-neighbors})=1/2$, strictly above $9/\alpha(G_{27}) = 1.5$).
     - $F_2(G_{27}) \le 625/81 = 7.7160493827$ (`numerical`, KKT residual `0.00` on `wick`, above $81/\alpha(G_{27}^2) = 81/36 = 2.25$).
   - **$C_7$ Benchmarks:**
     - $F_1(C_7) = \frac{T}{7}\bigl(3 - \frac{2c-1}{2c^2}\bigr) = 1.1877441940$ (`proved (written)` / exact 2D heptagon vertex $> T/3 = 1.105889$).
     - $F_2(C_7) \le 1.3648477412$ (`numerical`, root `1.168267`, HiGHS Frank–Wolfe + KKT residual `< 1e-10`, beating $F_1(C_7)^2 = 1.410736$, above $T^2/10 = 1.100692$).
     - $F_3(C_7) \le 1.6210899803$ (`numerical`, root `1.174724`, KKT residual `0.00` on `wick`, above $T^3/33 = 1.106584$).
   - **RLT + DNN SDP Collapse (`numerical`):** Adding $0 \le f \le 1$, $\begin{pmatrix} 1 & f^\top \\ f & X \end{pmatrix} \succeq 0$, $X \ge 0$, $Kf = \mathbf{1}$, $KX = \mathbf{1} f^\top$, and $(\mathbf{1}-f)(\mathbf{1}-f)^\top \ge 0$ still yields `1.00000000` on all of $C_5^1, C_7^1, G_{27}^1, C_7^2$ via $X = M \cdot X_{\mathrm{Schrijver}}$ and $f = (M/N)\mathbf{1}$.

---

## 3. Global $R(s) \ge 0$ Resolution (`HARD_PHASES.md` Closed for $s < 0.458300$)

1. **Theorem 2.1 (`proved (written)`):** Requiring $R(s) \ge 0$ for **all** $s \in \mathbb{F}_7^n$ alongside $A(0) = M$, $\max_{j\ne 0}|A(j)| \le M e^{-sn}$ ($0 < s < s_{**} = 0.458300$), and hard-shift zeros $R(d) = 1_{d=0}$ ($d \in \{0,\pm 1\}^n$) costs **zero exponential penalty** at full capacity $L = \Theta(C_7)$:
   $$\lim_{n\to\infty}\left(1 + \min_f \frac{D(f)}{M}\right)^{1/n} = \frac{T}{\Theta(C_7)}, \qquad \lim_{n\to\infty} (\min_h E(h))^{1/n} = \frac{1}{\Theta(C_7)}.$$
2. **Deterministic Gauss-Phase Corroboration (`proved (written)`):** Nondegenerate quadratic-form Gauss phases $\zeta^{Q_i}$ on $\mathbb{F}_7$-linear codes give a zero-randomness exact $R \ge 0$ upgrade with $E(h) \le \Lambda_{\mathrm{lin}}^{-n} e^{o(n)}$ ($\Lambda_{\mathrm{lin}} \ge \sqrt{7}$).
3. **$n = 1$ Uniqueness (`proved (written)` + verified):** At $n=1$, constraints uniquely force $R(s)/M = q + (1-q)\cos(6\pi s/7) \ge 0$ and $M \cdot E(h) = 1.1901597902$ identically across all phases $\phi \in [0, 2\pi)$.

---

## 4. Exact Rank-1 Coupling & Haemers–Frobenius Multi-Slice Bound

1. **Operator Identity & Trace/Truncation Barriers (`proved (written)`):** On $B$, $P = K^{1/2} D_f K^{1/2}|_{\mathrm{im}(K)}$. On $C_7^n$, $P^2 = P$ alone forces $f = \mathbf{1}_S$ (by $5+5-7=3$ Vandermonde inversion), whereas on $C_5^1$ ($3+3-5=1$) $U(\phi) = \mathrm{diag}(e^{-i\phi}, 1, e^{i\phi})$ yields non-Boolean real $f_\phi$ with $P^2 = P$. Under `HARD_PHASES`, $\mathrm{Tr}(P) = \mathrm{Tr}(P^2) = M$ and $\mathrm{Tr}(P^3) = o(M)$ force $\|P^2 - P\|_F^2 \ge (1 - o(1))M$ even under $\Theta(C_7) = T$.
2. **Non-Circular Haemers–Frobenius Bound (`proved (written)` + verified):** For any closed-neighborhood matrix $H$ ($H_{xx} = 1$, $H_{xy} = 0$ on $x \not\sim y$, $\|H\|_\infty \le \beta$, $\mathrm{rank}(H) = r$), $Y = D_f H D_f$ yields
   $$1 + \frac{D(f)}{M} \ge \frac{M}{2 \beta^2 r}$$
   directly across all $d \ne 0$ slices: separating $G_{27}$ at $\frac{1}{2}(9/7)^n$ ($H = (I - A)^{\otimes n}, \beta = 1, r = 7^n$) and passing $C_5^{2k}$ ($\mathrm{rank}(H) \ge \alpha(C_5^{2k}) = 5^k, \beta \ge 1 \implies \le 1/2 < 1$).

---

## 5. Cross-Family Probe (`gemini-4-neon-medium` + `claude-opus-5-5-medium`)

Both cross-family reviewers independently converged on two sharp structural verdicts:

1. **`F_n` + `Lemma X4` Is Doubly Blocked as an Upper-Bound Route (`proved (written)` / `refuted` as a direct $\Theta < T$ route):**
   - **Reversed implication & missing converse:** Motzkin–Straus yields $F_n \ge M/\alpha_n \iff \alpha_n \ge M/F_n$, which bounds $\alpha_n$ from **below**. Concluding $\Theta(C_7) < T$ from $F_n \ge e^{cn}$ ($c>0$) requires the unproved converse:
     $$\bigl(\exists (S_n)\text{ indep.},\ |S_n| = M e^{-o(n)}\bigr) \implies \bigl(\forall n,\ \exists f_n \ge 0:\ K f_n = \mathbf{1},\ \tfrac{1}{M} f_n^\top (I+A)^{\otimes n} f_n \le e^{o(n)}\bigr).$$
     Because $\|K\mathbf{1}_S - \mathbf{1}\|_{K^{-1}}^2 = M - |S|$ on $K \succeq 0$, $|S_n| = M/n = M e^{-o(n)}$ leaves $\Omega(1)$ relative $K$-residual error on $C_7$ (unlike $C_5^{2m}$ where $u_1 + u_1^2 = 1$ gives exact $K\mathbf{1}_S = \mathbf{1}$), and $G_{27}$ confirms $F_n$ can strictly exceed $M/\alpha_n$ ($25/9 = 2.778 > 1.5$).
   - **RLT+DNN collapse & mixed-mode cancellation:** Even with a converse, RLT+DNN collapses to `1.0` via $M \cdot X_{\mathrm{Schrijver}}$, and `Lemma X4` ($|\hat{p}(\pm 3 e_j)|^2 \le u_1^2 < u_1$) only prevents pure $\{\pm 3 e_j\}$ concentration, pushing weight into mixed $\{0,\pm 1,\pm 2,\pm 3\}^n$ modes where `C_5^4` KF ($\mathcal{C}_{4,2} = -4/125$) demonstrates negative cancellation without exponential growth.
2. **Extending `Theorem 2.1` Above $s_{**} = 0.458300$ (`open / first missing implication`):**
   - The Parseval ceiling is $\frac{1}{2}\log T = 0.599600$ (or $\frac{1}{2}\log\Theta(C_7) \ge 0.5905$). Elementary spectral moments ($K$-nullspace size $7^n - 5^n \sim 7^n$, neighborhood-$D(j)$ moment $\frac{1}{2}\log(10.2078/3) = 0.6122 > 0.599600$) do **not** rule out $s \in (0.458300, 0.599600)$.
   - Rather, $s_{**} = (1 - a/2)\frac{\log T}{2} = 0.458300$ is the exact **collision-absorption split barrier** where $(7/T)^{an}$ inverse-density slack absorbs the $(3T/7)^n$ closed-neighborhood collision excess ($a = \frac{\log(3T/7)}{\log(7/T)} = 0.471392$). Crossing into $(0.458300, 0.599600)$ at full capacity $L = \Theta(C_7)$ requires either a globally mixed (non-$a$-split) $R \ge 0$ construction or a sharper non-split collision lower bound on the $\{\pm 2\}$-shells.
