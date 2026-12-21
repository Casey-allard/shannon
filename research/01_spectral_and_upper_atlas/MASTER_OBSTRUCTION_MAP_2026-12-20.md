# Master Obstruction Map — Breaking $\Theta(C_7) < \vartheta(C_7)$

**Date:** 2026-12-20  
**Target:** Open-theorem upper bound $\phi(C_7) < \vartheta(C_7) = 3.3176672073940954$ (current certified Lean 4 sandwich: $3.258840066218353 \le \Theta(C_7) \le 3.3176672073940954$, audited $d=700$ lower checkpoint $3.2588407547461085$, with $\vartheta(\overline{C_7}) = 1 + \sec(\pi/7) \approx 2.109916$).  
**Scope:** Complete ledger of every upper-bound engine, algebraic/analytic barrier, and numerical verification from `exp79`–`exp133`, 2026 literature audits, and DeepSeek commits `469ea0d5`, `6952a737`, `9805c248`, `a85f4e8b`, `bf58fc3d`, and `380d7f28`.

---

## 1. Mandatory 3-Gate Filter (Any Valid Candidate Must Pass All Three)
1. **Valid & Submultiplicative:** $\phi(\overline{K}_m) \ge m$ and $\phi(G \boxtimes H) \le \phi(G)\phi(H)$.
2. **$C_5$ Calibration:** $\phi(C_5) \ge \sqrt{5} = 2.236068$.
3. **Complement Duality (`ComplementDuality.lean`):** $\phi(C_7)\phi(\overline{C_7}) \ge 7$, so $\phi(C_7) < \vartheta(C_7)$ forces $\phi(\overline{C_7}) > 1 + \sec(\pi/7) \approx 2.109916$.

---

## 2. Closed Engines & Verified Obstructions (`exp79`–`exp89` + Literature)

| Bucket / Engine | Specific Constructions Tested | Exact $C_5$ / $C_7$ Result | Exact Obstruction / Closure |
|---|---|---|---|
| **1. Volume / Nonnegative Packing** | Convex-body packing, Brascamp–Lieb, fractional clique cover | $\bar{\chi}_f(C_7) = 3.5$ | Nonnegative weights cannot produce signed cancellation; integrates to $\bar{\chi}_f(G) = n/2$. |
| **2. $GL$-Invariant / Rank / Haemers / CVZ** | Fractional Haemers $\mathcal{H}_f^{\mathbb{F}}(C_7)$ (all char, `cycle21 A21.1`), Yinan Li $O_p(G)$ (Dec 9, 2026, entanglement-assisted), Mergen clique-fitting CVZ (Dec 6, 2026), $P_3$-fitting 3-tensor CVZ (`exp79`–`exp80`), $SL_r^3$ nullcone (`exp81`) | $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5$; $P_3$ product $T_{ijk} = M_{ij}M_{jk}$ gives $F_{1/3} = 5.5934$; exact rank-$(4,4,4)$ $P_3$-tensors exist (`tail=1.49e-11`) but generic $F_\theta = 4$; nullcone error floor quantized at `0.5`/`1.0` ($C_5$) and `1.0`/`2.0` ($C_7$) | Clique-fitting rank/slice/partition/CVZ rates collapse to $n/2 = 3.5$. The 2026 Rényi/$O_p$ continuum lives in the entanglement-assisted spectrum (no classical point below $\vartheta(C_7)$). $P_3$-fitting 3-tensors cannot enter $SL_3^3$/$SL_4^3$ nullcones over $\mathbb{R}/\mathbb{C}$. |
| **3. Hilbert-Space / PSD / Orthogonal Rep** | Lovász $\vartheta$, Mghirbi–Douglas Rényi continuum $\vartheta_\alpha$ ($\alpha \in [0,2]$, Oct 14, 2026), 3-tensor projective umbrella $\Phi_3$, Bombieri norm, Riesz–Thorin basis-dependent classical-only $\vartheta_{\text{RT}, p}$ (`exp84`–`exp85`) | Every $\vartheta_\alpha \ge \vartheta$; $\Phi_3(G) \ge n/\lambda_{\max}(M) \ge \vartheta(G)$; $\vartheta_{\text{RT}, p}$ valid (`lhs/rhs <= 0.998`) but $\frac{d}{dp}\log\vartheta_{\text{RT}, p}\big|_{p=2^+} = 0.000000$ on $C_5$ ($\mathbb{R}^6$) and $C_7$ ($\mathbb{R}^{10}$) | All contractive $\ell_2$ projections are Hermitian ($\to \vartheta$); Bombieri norm = Frobenius norm on $\operatorname{Sym}^d$; non-symmetric $\|M\|_2$ and numerical radius $w(M)$ symmetrize via $\frac{M+M^\dagger}{2}$ back to $\vartheta$. |
| **4. Banach-Space / Operator-Norm Extensions** | Contractive projections on $\ell_p$ ($p \ne 2$), oblique projections, asymmetric $\|A\|_{p \to q}$ on Haemers matrices ($A_I = I_m$) | $\ell_p$ ($p \ne 2$) $\to 3.5$; oblique $\to \ge 3.5$; $\|A\|_{p \to q}$ ($p \le q$) $\to 1$; ($p > q$) breaks $\boxtimes$ | Ando's theorem forces contractive $\ell_p$ ($p \ne 2$) projections to be disjoint blocks ($\bar{\chi}_f$). Unbounded oblique idempotents admit only $\operatorname{Tr}$ ($\mathcal{H}$). $\|A\|_{p \to q}$ for $p > q$ violates multiplicativity on Hadamard matrices ($\|H_2\|_{\infty \to 1}=2$ vs. $\|H_2^{\otimes 2}\|_{\infty \to 1}=8 > 4$). |
| **5. Krein-Space $\alpha = 0$ Relaxation** | $\Theta_{\text{Krein}}$ with $|v^\dagger J v|^\gamma$ damping (`exp82`–`exp83`) | Passes $(1,1),(2,1),(2,2)$ at $\gamma=1$; violates packing at $(3,1)$ (`1.038992`), $(3,3)$ (`1.045595`), $(4,2)$ (`1.096490`) | Indefinite null-cone blow-up destroys submultiplicative packing above signature $(2,2)$. |
| **6. Higher-Degree Polynomial & Tensor Cones** | Raw Cubic Gårding $\mathcal{G}_3 = \mathcal{COP}_3$ (`exp86`), Degree-3 SOS $\mathcal{K}_{3,\text{SOS}}$ (`exp87`), Degree-4 Pure SOS $\mathcal{K}_{4,\text{SOS}}$ (`exp87`), Lorentzian / Gårding hyperbolic cubics | $\mathcal{G}_3$: $\psi_3(C_5)=2.001$, $\psi_3(C_7)=3.018$, $C_5^{\boxtimes 2}$ ratio `0.6412`; $\mathcal{K}_{3,\text{SOS}}$: `min_simplex=-725,220` on $C_5^{\boxtimes 2}$; $\mathcal{K}_{4,\text{SOS}}$: $\psi_4(C_5)=2.000$, $\psi_4(C_7)=3.000$, $C_5^{\boxtimes 2}$ `min(Z>=0)=-0.0053`, `min(real)=-7.65e7` | **Diagonal-Positivity vs. Slot-Misalignment Dichotomy:** Unsymmetrized tensor-PSD cones force positive diagonals on non-edges ($T_{kii} \ge c > 0$, $T_{ijij} \ge c > 0$). Symmetrized SOS cones cancel diagonals via $S_d$-permutations, which blows up negatively on misaligned slot pairings in $T \otimes T$. Hyperbolic/Lorentzian cubics have Hessian signature $(1, n-1)$ (concavity/upper bound at uniform), opposite to the convexity/lower bound needed. |
| **7. Entropic / Chain-Rule / Non-Shannon** | Classical channels $W$, non-clique auxiliary variables $P(U \mid X)$, multi-letter induced-subgraph covers, 4-variable Shannon + Zhang–Yeung + Ingleton LP on $(X_1, X_2, E_1, E_2)$ (`exp88`) | $C_5^{\boxtimes 2} \le 5.000$, $C_7^{\boxtimes 2} \le 10.500$ under Shannon, ZY (all 24 perms), and Ingleton $\to$ rate `3.5` | Classical channel capacity $\ge \log\bar{\chi}_f$ (Jensen); proper induced subgraphs of $C_7$ are forests ($\Theta(H) \ge |V(H)|/2$); multi-letter induced-subgraph covers satisfy $\frac{n}{k}\vartheta(H) \ge \vartheta(G)$; the fractional-edge-cover polymatroid achieving $\bar{\chi}_f^{d-1}\alpha$ is itself Ingleton-valid. |
| **8. Characteristic-$p$ $P_3$ Slice Rank** | Exhaustive $\mathbb{F}_2$ (256) and $\mathbb{F}_3$ (6,561) circulant $P_3$-fitting 3-tensors + Sawin–Tao $\rho_{\min}(\Phi)$ on $4 \times 4 \times 4$ nullcone supports (`exp89`) | Circulant min flattening rank `(4,4,5)` ($C_5$), `(6,6,7)` ($C_7$) over both $\mathbb{F}_2, \mathbb{F}_3$; general flattening rank $\ge \operatorname{minrk}_{\mathbb{F}}(C_7) = 4$; Sawin–Tao: `a+b+c<=3` gives `3.4530`, minus `(1,1,1)` gives `3.4382`, `W_4+(0,1,1)+(0,1,2)` gives `3.3594`, `W_4+(0,1,1)` drops to `3.0567` | Diagonal columns $(j,j)$ of $T_{(1)}$ form a Haemers matrix, forcing flattening rank $\ge 4$ over every field. Sparse $4 \times 4 \times 4$ nullcone supports jump straight across the `[3.25884, 3.31767)` window (`3.3594` $\to$ `3.0567 < 3.25884`, impossible on $C_7$). |
| **9. Fourier Hypercontractivity & Motzkin–Straus $N(e)^{\otimes d}$ Saddle** | $T_\rho$ on $\mathbb{Z}_7^d$; $N(e) = I + eA_{C_7}$ ($e \in (e_{\text{Lov}}, 1]$) exact spectra on $C_7^1, C_7^{\boxtimes 2}, C_7^{\boxtimes 3}$ (`exp94`–`exp97`); analytic $d \to \infty$ macroscopic $e=1$ type-class saddle (`exp98`) | At $e=1$: $C_7$ at $\vartheta$ has $\Lambda_{\text{neg}} = +0.6726$ (`1.9594^d` headroom, $p^* \approx (0.744, 0.256, 0, \varepsilon)$), strictly larger than tight $C_5$ (`+0.6318`, `1.8810^d`). `b=1` carries 98.8% of `neg` at $d=3$ but scales only as $O(d)$ vs. $2.11^d$ Parseval mass. | Pure Parseval + volume + eigenvalue-magnitude bounds have exponential spare headroom at $d \to \infty$. First-order $E_1 \ge d/\cos(\pi/7)$ is $O(d)$ and vanishes against $2.11^d$ bulk modes. |
| **10. Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm** | Schrijver $\vartheta'$, Szegedy $\vartheta^+$ (`exp99`), $\mathcal{DNN}^* = \mathcal{PSD}+\mathbb{R}_+$, $\mathcal{PPT}^*$, $\mathcal{DD}$, Clifford $Cl_{p,q}$, 3-tensor projective norm $\|T\|_\pi$ | $\vartheta' = \vartheta = \vartheta^+$ identically on $C_5, C_7, \overline{C_7}, C_7^{\boxtimes 2}$ (optimal $X_{\text{th}}$ already has $\min X_{\text{th}} = 0$). $\|T\|_\pi \ge n = 7$. | Optimal $X_{\text{th}}$ is entrywise nonnegative (so Delsarte/Cohn–Elkies LP $= \vartheta' = \vartheta$ on $C_7$). Duals of $\mathcal{DNN}, \mathcal{PPT}, \mathcal{CP}$ fail $\otimes$-closure. $Cl_{p,q}$ embeds in matrix algebras ($\to \vartheta$ or $\mathcal{H}_f$). $\langle T, \mathbf{I}_n\rangle = n, \|\mathbf{I}_n\|_{\text{inj}} = 1 \implies \|T\|_\pi \ge n$. |
| **11. Croot–Lev–Pach / Tao Polynomial Slice-Rank on $\mathbb{F}_7^d$** | Minimum total degree $D$ of $g(x,y,z)$ (3-var) and $D_2$ of $f(x,y)$ (2-var) over $\mathbb{F}_7$ and $\mathbb{R}$ fitting $C_7$ (`exp100`) | 3-var over $\mathbb{F}_7$: infeasible for $D \le 9$, first feasible at $D = 10 \implies \Gamma_7(10/3) = 7.000000$. 2-var: $D_2 = 4 \implies \Gamma_7(2) = 6.156205$. | Avoiding the 4 non-edge differences $\{2,3,4,5\} \subset \mathbb{F}_7$ costs degree 4 per pair, pushing 3-var degree past the trivial threshold $D = 9$. |
| **12. Low-Order ($U^2$) Cauchy–Schwarz Additive Energy** | Exact additive energy $E_{\text{add}}/|I|^3$ and Gowers $U^3$ ratio on $C_5^1, C_5^{\boxtimes 2}, C_7^1, C_7^{\boxtimes 2}, C_7^{\boxtimes 3}$ (`exp100`); $L^4$ Cauchy–Schwarz against $B = \{-1,0,1\}^d$ (`exp101`) | $C_5^{\boxtimes 2}$: $E_{\text{add}}/|I|^3 = 1.000$, $U^3 = 1.000$. $C_7^{\boxtimes d}$: $E_{\text{add}}/|I|^3 = 0.704 \to 0.494 \to 0.246$; $U^3 = 0.407 \to 0.161 \to 0.0273$; $\sum |\hat{x}|^4$ stalls (`2.42 -> 2.56`) while $\sum |\hat{x}|^2$ doubles (`4.90 -> 10.39`). | Sharpest $L^4$ Cauchy–Schwarz lower bound from $I - I \cap B = \emptyset$ is $\sum_{\chi \ne 0} |\hat{x}|^4 \ge (3/7)^d < 1$ (vacuous). Random set of size $\vartheta^d$ has $\mathbb{E}[E_{0,\text{non-DC}}] = 1.0000$ (since $1 + 2r_1 + 2r_2 = \vartheta(C_7)$ identically) and $4.717^d$ expected edges. |
| **13. Schatten-$p$ Pinching & $\ell_p$-Bessel ($p < 2$)** | Schatten-$p$ pinching ($p \ge 1$) and $\ell_p$-Bessel ($p < 2$) corners (`exp102`–`exp103`); exact $\mathbb{Z}[\rho]$ cubic ring ($\rho = 2\cos(\pi/7)$) | Schatten-$p$ uniform radius on $C_7$: `0.301417` ($p=1$), `0.1655` ($1.5$), `0.1389` ($2$), `0.0120` ($4$). $\ell_{1.5}$-Bessel: $C_5$ `b1=2.160 (b1^2=4.665 < 5)`, $C_7$ `b1=3.036 (b1^2=9.217 < 10)`, `op1^2=1.325 < 1.403=op2`. | Schatten-$p$ pinching ($p \ge 1$) collapses inside $\operatorname{TH}(\overline{G})$ via operator Jensen. $\ell_p$-Bessel ($p < 2$) fails Gates 1 & 2 on $C_5^{\boxtimes 2}$ and $C_7^{\boxtimes 2}$. $\mathbb{Z}[\rho]$ gives exact zero-drift Lean arithmetic ($e_{\text{Lov}} = 2+\rho-\rho^2$, $\vartheta(\overline{C_7}) = 5+2\rho-2\rho^2$), not a new bound. |
| **14. Clique 3-Tensor Functor $T_G^{(3)}(c)$** | Strong-product functor $T_{G\boxtimes H}^{(3)} = T_G^{(3)} \otimes T_H^{(3)}$ with $T_{iii}=1$, $T_{i,i,i\pm 1}=c$, $0$ off-clique (`exp106`) | For all $c \in \mathbb{R}$: $7\times 49$ flattening rank $= 7$ (`min_sv/max_sv >= 0.134`), $D_7$-symmetric quantum functional LB $F_{(1/3,1/3,1/3)} = 7.000000$ ($C_5$: `5.000000`). | Breaks $C_7 / \overline{C_7}$ symmetry, but off-diagonal edge entries cannot cancel the $(i,i,i)$ diagonal across 3-tensor flattenings. |
| **15. Asymmetric $\ell_p \to \ell_q$ ($p > q$) & Biorthogonal Lovász** | Zero-on-non-edges $A_{ii}=1$, non-symmetric $A_{ij}$ on edges under $\|A\|_{p\to q}$ (`(2,1),(3,1.5),(4,2),(2,1.5),(inf,2)`); biorthogonal-handle $(u_i, v_i)$ Lovász (`exp107`) | Every tested $(p,q)$ ($p>q$) minimizes at $A=I_n$ (`c=[0,0]`) $\implies$ trivial `C5=5.0`, `C7=7.0` (`K2(c)` norm strictly increases for $c \ne 0$). Biorthogonal $\langle u_i,v_i\rangle=1$ with $\|u_i\|\|v_i\|\le 1$ forces $u_i=v_i$. | Adding off-diagonal entries to $I_n$ increases $\|A\|_{p\to q}$ ($p>q$) with zero cancellation. Cauchy–Schwarz equality locks bounded biorthogonal handles identically to Lovász $\vartheta$. |
| **16. Fractional / Non-Commutative Haemers $\mathcal{H}_f^{\mathbb{F}}$** | $k$-block Haemers fits ($k \ge 1$) + exact 256-var submodular polymatroid LP over all $2^7$ subsets (`exp107`) | Exact 6-line submodularity proof + $k=2$ realization: $\mathcal{H}_f(C_5)=5/2$, $\mathcal{H}_f(C_7)=7/2$, $\mathcal{H}_f(C_9)=9/2$, $\mathcal{H}_f(\overline{C_7}) \ge 7/3$. | Holds over every field, skew field / division ring, and $\mathrm{II}_1$ von Neumann factor (any submodular dimension). Locked at $7/2 = 3.5 > \vartheta(C_7)$. |
| **17. Single-Kernel $L^{2q}$ Hölder & Codim-1 Bohr $\vartheta_{\text{bias}}$** | $K(e)=(I+eA_{C_7})^{\otimes d}$ $L^{2q}$ Hölder ($q \in [1,\infty]$) (`exp109`); single-hyperplane $\vartheta_{\text{bias}}(C_7^{\boxtimes d};\chi,\gamma)$ & induced $H(\chi,S)$ (`exp110`) | $L^{2q}$ Hölder LB $\le$ flat-random baseline for all $q$ ($q=\infty$: `0.999992x`). Single-mode $\vartheta_{\text{bias}}$ at $\gamma=0.68$: ratio `1.000000` ($d=1,2,3$); $\gamma=1.00$ climbs `0.492 -> 0.692 -> 0.863 -> 1.000`. | Single-kernel $L^{2q}$ is blind to flat $B_{\ge 1}$ spectra. Codim-1 Bohr restriction loses at most a constant factor $\ge 1/7$, never exponential in $d$. |
| **18. Multi-Mode Bohr-Set Dichotomy** | Full-rank ($r=d$) heavy-mode analysis on $d=4..7$ record codes (`exp111`), $r=2$ Bohr-bias SDP on $C_7^{\boxtimes 2}$ (`exp112`), Fourier-flattening 1-swap SA (`exp113`) | Full-rank $r=2$ bias drops $\vartheta$ (`3.244/dim` at $\gamma=0.50$, `3.181/dim` at $\gamma=0.65$), and record codes have rank $d/d$. However, `d=4, M=95` (`3.122/dim`) flattens to $\max|\hat{x}|=0.2987$ (`L4=0.6389`), and record $b=1$ mass drops `63.4% -> 24.2%` ($d=4..7$). | Blocked without an Inverse Theorem ruling out flat-spectrum independent sets at $(\vartheta-\varepsilon)^d$; no quasi-random upper bound exists to close the dichotomy. |
| **19. $2^d$-Cube Hole-Counting / Parity Defect** | Disjoint $2^d$-cube packing $I+\{0,1\}^d$ with hole set $U = \mathbb{Z}_7^d \setminus (I+\{0,1\}^d)$, $|U|=7^d-2^d|I|$ (`exp116`) | 1-D line parity gives $|U|\ge 7^{d-1}$ (proving $\alpha(C_7^{\boxtimes 2})=10$ via $|U|\ge 9$, exact classical analogue of Mergen's Gap Lemma). | Asymptotically dead: at $\vartheta(C_7)^d$, covered fraction $(2\vartheta/7)^d = (0.947905)^d \to 0$ ($|U|/7^d \to 1$). Any $\Omega(7^{d-1})$ defect bound cannot beat $3.5$. |
| **20. $\ell_\infty$ (`max x_0`) & Degree-2 / Shor Optimal-Face Booleanity** | Exact LP (`B_0=0` + $2^d$-cliques) `max x_0` for $d=1,2,3$ & CLARABEL SDP on $\operatorname{TH}(C_7^{\boxtimes 2})$ (`exp117`); degree-2 Shor lifting & PSD-kernel $x^T A x \le \sum x_v$ | LP `max x_0` climbs `0.6039 (d=1) -> 0.7888 (d=2) -> 1.0000 (d=3)`. Exact SDP on $C_7^{\boxtimes 2}$ gives `0.5932` at $\vartheta$ but hits `1.0000` at $\rho=3.26$. Degree-2 Shor lifts $\sum x_v^2 \mapsto \operatorname{Tr}(Y) = \sum x_v$ (ratio `1.000`). | $\ell_\infty$ fails by $d=3$ (and at $\rho=3.26$ on $d=2$). No degree-2/Shor SDP or $\text{diag}\cup E$ PSD kernel can certify $\Phi_d < 1$; certifying $\Phi_d < 1$ requires degree-4 (Lasserre-2) or a non-SDP bound. |
| **21. Pure $g$-Parseval Water-Filling (`exp120`)** | Weighted Parseval $\sum_{B_{\ge 1}} w(\chi)|\hat{x}(\chi)|^2 \le B_d = \frac{7^d}{\vartheta^{2d}}\operatorname{Var}(g)$ + $|\hat{x}(\chi)|^2 \le 1$ with $w(\chi)=\prod 4\cos^2(\pi\chi_j/7)$ | Certifies $C_7^1$: $\Phi_1 \le 0.506041$ ($C_5^1$: `0.527864`), then blows up for all $d \ge 2$: $\Phi_2 \le 1.5225$, $\Phi_3 \le 8.3857$, $d\to\infty$ rate `6.2526` vs. `2.1099` (`2.96x`; $C_5$: `4.7428` vs. `2.2361`). | $\operatorname{Var}(g)$ is exact for $0$-$1$ independent sets ($B_d \sim (2\cdot 7/\vartheta)^d = 4.22^d$), and dropping physical positivity $x \ge 0$ lets water-filling saturate high-$b$ modes where $w(\chi) \to 0.198^d$. |
| **22. Naive 3-Point $S_3$-Efficiency & Macroscopic $B_0$-Leakage (`exp122`–`exp123`)** | Cubic Booleanity $\Phi_d^{(3)}$, phase coherence $S_3/S_{3,\text{abs}}$, and $(h_{B_{\ge 1}}*h_{B_{\ge 1}})$ $B_0$-leakage on $P_d(\vartheta)$ (`d=1..3`) and record codes (`d=4..7`) | On $P_d(\vartheta)$, $\Phi_d^{(3)}$ shrinks `0.250 -> 0.202 -> 0.169` (`eff=0.289` at $d=3$). However, real `d=7 (3686)` code hits `100%` of $S_3$ with `eff=0.1003` (`S3_abs` has `10x` surplus!), and zero-phase $B_0$-leakage decays as $(5/7)^d \to 0$ (`8.8%` at $d=7$). | Raw phase-frustration bounds fail because $S_{3,\text{abs}}$ outgrows $S_{3,\text{tot}}$ exponentially. Actual `d=4..7` codes still use `1.75–2.05%` $B_0$ mass (`3.0–4.9x` phase suppression below $(5/7)^d$). |
| **23. Non-Convex Schatten-$p$ Quasi-Norm ($0 < p < 1$) on Fitting Matrices (`exp124`)** | Valid $\otimes$-multiplicative $\|A\|_{S_p}^p / k$ on symmetric, non-symmetric, and $k=2$ block fitting matrices ($A_{ii}=I_k, A_{ij}=0$ on non-edges) | $C_5$: min `3.348` ($p=0.20$); $C_7$ ($k=1$): min `5.166` ($p=0.35$); $C_7$ ($k=2$): min `5.006` ($p=0.50$, 7 sv $\approx 2.00$). | Weyl's inequality ($\sum\sigma_j \ge 7k$) + `exp107` ($\operatorname{rk} \ge 3.5k$) locks $\|A\|_{S_p}^p / k \ge 3.5 > \vartheta(C_7)$ for all $p > 0$. |
| **24. Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors (`exp125`)** | Biorthogonal cone-Bessel on $\mathcal{L}_{3,p} \times \mathcal{L}_{3,q}$ ($p \ne 2$); complete classification of $\mathcal{M}=\{=,\sim,/\}$ 3-tensor functors under Strassen $F_{(1/3,1/3,1/3)}$ | $\mathcal{L}_{3,p}$ Bessel ratio `= 50.25 >> 1` ($p=1.5..4$). Only two non-trivial scalar 3-tensor functors exist: Clique3 `(h2,h2,h2)` gives $F=7.000$ ($C_7, \overline{C_7}$); $P_3$ `(h2,h2,h3)` gives $F=6.349$ ($C_7$), `6.366` ($\overline{C_7}$). | Conic Bessel $I - P_I \in \operatorname{Pos}(K)$ requires split faces ($\to \bar{\chi}_f$), while Peirce-order $\sum e_i \preceq e$ requires symmetric self-dual cones (Koecher–Vinberg $\to \vartheta$). Idempotence of $\mathcal{M}$ forces `0-1` scalar functors (no signed cancellation). |
| **25. Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero (`380d7f28`, `exp126`–`exp127`)** | Exact $D_{14}^d \rtimes S_d$-averaged $\binom{d+3}{3}$-var LP with box, vertex$\times$clique, clique$\times$clique RLT, Shor/PSD, and exact `edge=0` ($X_{uv}=0$) for $d=1..7$ | Base RLT-2 certifies $\Phi_1\le 0.6039$, $\Phi_2\le 0.7677$ (exact $\mathbb{Q}(s)$ dual `380d7f28`), $\Phi_3\le 0.9782$; `+C×C` tightens to `0.5060, 0.6711, 0.9394`; `+edge=0` is `INFEASIBLE` for $d=1,2,3$. **All three saturate at `1.000000` for $d \ge 4$** (and $d\ge 3$ on $\rho=3.30$). | Even the strongest possible degree-2 moment LP (all RLT-2 + PSD + exact independent-set edge zeros) hits `1.000000` at $d=4$; certifying $\Phi_d < 1$ at $d\ge 4$ provably requires $\ge$ degree-3/4 moments (Lasserre-2 / 3-point constraints). |
| **26. UOR Degree-4 Frame Superoperator (`D61/S34–S36`) & 2-Point Triangle / Subcube-$\alpha$ Cuts (`exp128`)** | Degree-4 frame superoperator $\mathcal{F}_S = \sum_{v\in S} q_v q_v^T$ on $\operatorname{Sym}^2(\mathbb{R}^{5^d})$ ($q_v=\operatorname{svec}(u_v u_v^T)$); Padberg triangle cuts ($12{,}650$ triples at $d=4$), 1D/2D/3D subcube $\alpha(C_7^k)\in\{3,10,33\}$ cuts, and 1D-fiber $\times$ $2^d$-clique RLT on `exp127` | $\mathcal{F}_{\text{all}}$ gives $7/\lambda_{\max}(G^{\circ 2})=4.3318$ ($C_5$: `2.8346`), uniform $\lambda_{\max}(\mathcal{F}_x)=0.7659^d\to 0$. At $d=4$, `exp127` pseudo-moment has max 1D/2D/3D fiber sums `(1.513, 4.472, 17.307)*c` (well below `(3, 10, 33)*c`); adding **all** triangle, subcube-$\alpha$, and fiber$\times$clique cuts leaves $\Phi_4 = \Phi_5 = \Phi_6 = 1.000000$ (and `1.000000` at $d=4,5$ on $\rho=3.30$). | By the Schur Product Theorem, $G^{\circ 2}$ is itself an orthonormal rep of $C_n^{\boxtimes d}$, so $\mathcal{F}_I\preceq I_{D_2}$ can never beat $\vartheta(C_7)^d$ (strictly weaker since $G_{\text{edge}}=0.555\implies G_{\text{edge}}^2=0.308$). At $d\ge 4$, low density $c=(\vartheta/7)^4=0.05046$ makes **every** 2-point LP cut (cliques, triangles, odd holes, subcube-$\alpha$) slack; breaking $d=4$ provably requires true 3-point PSD moments $M^{(0)}_{vw}=\mathbb{E}[x_0 x_v x_w]\succeq 0$ (Terwilliger / Lasserre-2). |
| **27. Fixed-Level Terwilliger / Lasserre-$k$ Hierarchy (`exp129`–`exp130`)** | Exact full $H_0$-reduced 3-point Terwilliger SDP $\vartheta_3(C_n^{\boxtimes d})$ ($423$ triple vars, 10 Schur-Weyl blocks max `30×30` at $d=3$, CLARABEL `gap=5.1e-9`) + $(E^d)$-only block comparison (`d=1..4`) | $(E^d)$ alone collapses identically to $\vartheta(C_7)^d$ (averaging $\{2,5\}$ erases $P_4$ adjacency in $\overline{N}(0)$). Full 10-block $\vartheta_3$ beats $\vartheta^d$ at every finite $d$: $C_5^1=2.000$, $C_5^2=5.000$, $C_7^1=3.000000$ (`3.0000/dim`), $C_7^2=10.259283$ (`3.2030/dim`), $C_7^3=35.127881$ (`3.2750/dim`, killing $\rho=3.30$ at $d=3$). **However**, $\vartheta_3(C_7^d)/\vartheta(C_7)^d$ climbs `0.9043 -> 0.9321 -> 0.9620 -> 1.0000`! | **Asymptotic Fixed-Level Kill:** Conditioning on $k-1=O(1)$ vertices deletes at most $(k-1)3^d$ of $7^d$ vertices. By vertex-transitivity, $\vartheta(\overline{N}(0)) \ge (1-(3/7)^d)\vartheta(C_7)^d$ (giving `8.985237, 33.642745, 117.065010` at $d=2,3,4$; corrected in §6 E1), so for **every** fixed level $k$, $\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d \ge 1 - O(k(3/7)^d) \to 1$, locking $\lim_{d\to\infty}\vartheta_k(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7) = 3.317667$. |
| **28. $C_7^{\boxtimes 2}$ Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, & Lee–Yang Zeros (`exp131`–`exp133`)** | Direct $C_7^{\boxtimes 2}$ `minrk` + catalytic $\mathcal{H}(C_7\boxtimes H)/\Theta(H)$; product-state separability of $P_I, I-P_I$ in $(\mathbb{C}^5)^{\otimes 2}$; signed tropical hyperfield rank $\operatorname{rk}_{\mathbb{T}\mathbb{S}}$ on $I_4$; exact independence polynomial $Z_{C_7^{\boxtimes 2}}(x)$ roots | Circulant `minrk`: `9` ($C_5^2$), `25` ($C_7^2$). Bukh–Cox multiplicativity of $\mathcal{H}_f^{\mathbb{F}}$ forces $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12.25 \implies \ge 13$ over every field. Signed tropical rank of $I_4$ is $\le 3$ (explicit verified rank-3 factorization). $Z(C_7^{\boxtimes 2}; x)$ (deg 10, `i_10=980`) is 100% real-rooted (`0/10` complex roots, `min|r|=0.07315`). | Multiplicativity of $\mathcal{H}_f^{\mathbb{F}}$ kills both $C_7^{\boxtimes 2}$ rank-11 and catalytic Haemers ($\ge 3.5$). $P_x$ is trivially separable for all $x\ge 0$, while $I-P_I$ is already bound-entangled on $C_5^{\boxtimes 2}$ (the Pentagon UPB). $\operatorname{rk}_{\mathbb{T}\mathbb{S}}$ fails Gate 1 ($I_4\le 3$). Real-rootedness of $Z$ yields only Turán-type *lower* bounds on $\alpha$. |

---

## 3. DeepSeek Campaign Closures (2026-12-20)
- **Commit `469ea0d5` (Lower-Bound & Track B):**
  - `d=6` band CP-SAT on `M=1,109`: two-slice `(5,6)` `306/308`, `(6,0)` `319/322`, `(4,5)` `317/321`; three-slice `(4,5,6)` `471/705`, target $\ge 472$ `UNKNOWN/706`. No $M \ge 1,110$ witness.
  - `d=7` local-release obstruction: screened 1–4 occupied 2D fibers and all `129,625` 4-cell free sets under base-cell quotient; no route past `M=3,670`.
  - Track B stopped on Theorem A29.1 ($F_{1/3} = N$ on clique-support phase-weighted 3-tensors).
- **Commit `6952a737` (Entanglement-Assisted & Classical-Only Diagnostics):**
  - **$\alpha^*(C_7) \le \lfloor \vartheta(C_7) \rfloor = 3$** (Beigi relaxation): size-4 entanglement-assisted code on $C_7$ is impossible in any dimension.
  - **$\alpha^*(C_7^{\boxtimes 2}) \le \lfloor 11.006916 \rfloor = 11$:** $m = 11$ remains **undecided** (neither a $d \le 4$ POVM witness nor an exclusion proof).
  - **$\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2$** in all characteristics (`cycle21 A21.1`).
  - No new classical-only spectral point passed the 3 gates.
- **Commit `9805c248` (Curvature-Asymmetry Probe — 5 Candidates + 1 Repair Killed):**
  - **Rank-inequality convex-corner homotopy $C_a$:** At $a=2/5$ gives $f(C_7)=3.28125 < \vartheta(C_7)$, $f(\overline{C_7})=2.1875$, passes $C_5$, but fails Gate 1 ($\otimes$) on $C_5^2, C_7^2, C_7 \boxtimes \overline{C_7}$ for all $a > 0$ (for $a \ge 1$, $C_a = \mathrm{QSTAB}$ and $f_a = \alpha$).
  - **Theta-controlled repair:** Passes $n=1,2$ screen, but reduces to $\alpha$ for $a \ge 1$ and fails submultiplicativity at $C_7^3 \boxtimes C_7^3$ ($1109 > 33^2 = 1089$).
  - **Odd-hole + clique LP $\phi_{\mathrm{OH}}$:** Gives $(3, 7/3)$ at $n=1$, fails $C_5$ ($2 < \sqrt{5}$) and collapses to $(7/2)^n$ on $C_7^n$ and $(5/2)^n$ on $C_5^n$ for all $n \ge 2$.
  - **Fractional biclique cover $\phi_{\mathrm{rect}}$:** Valid submultiplicative bound (`5, 7, 14/3` on $C_5, C_7, \overline{C_7}$), but $7 \gg \vartheta(C_7)$ and not a spectral point (fails co-homomorphism monotonicity on $P_4 \le \overline{K_2}$: $3 > 2$).
  - **Complement-reflection theta mixture $F_t$:** Reproduces scalar asymmetry for $0 < t \le 0.03953$, but fails Vrana (P3) on $\overline{K_2}$ and gives $f_t(P_6) = 3^{1-t}2^t < 3$.
  - **Local perfect-subgraph saturation corner $C_{\mathrm{loc}}$:** Fails Gate 2 ($f(C_5)=2$) and fails lower tensor inclusion on $C_5^2$ (mass $5/4 > 1$ on independent 5-set).
- **Commit `a85f4e8b` (`2026-12-20_alpha-star-c7-sq/` — Audit of $\alpha^*(C_7^{\boxtimes 2})$ & Mergen Preprint):**
  - **Verdict:** Unrestricted $10 \le \alpha^*(C_7^{\boxtimes 2}) \le 11$ remains **open**; Mergen's claimed proof (`entanglement-assisted-zero-error-odd-cycles.html`, Dec 17/19, 2026) is **unverifiable from the public record, not refuted** (4-of-25-page preview PDF only; no proof, operator definitions, Lean, or code; supplied `…-odd-cycles-review.html` URL is 404).
  - **Exact Gap Lemma target:** For $2\times 2$ cliques $Q$ of $C_n^{\boxtimes 2}$, $d(Q)=\operatorname{Tr}(H-\sum_i A_i(Q)) \ge 0$ with $\sum_Q d(Q) = n^2 - 4m$, so $m \le (n^2-9)/4 \iff \sum_Q d(Q) \ge 9$ (excluding defect $D=5$ at $n=7, m=11$; $R(Q)$ is generically indefinite for non-uniform $H$).
  - **NPA, POVM & $C_7^{\boxtimes 3}$ checks:** Degree-2 NPA reduces to 21 vars with threshold $\vartheta(C_7)^2 = 11.006916$ (feasible `540×540` witness at $m=11$). POVM search ($r=3..6$) found no $m=11$ witness (`best Fo = 0.312592`, negative numerical evidence only). Higher-power $C_7^{\boxtimes 3}$ bound requires $n \ge 6k$ (fails at $(7,3)$; formal RHS `36.307 > 36`).
- **Commit `bf58fc3d` (`2026-12-20_alpha-star-c7-sq-close/` — Degree-3 NPA-2 & Gap Lemma):**
  - **Verdict:** $10 \le \alpha^*(C_7^{\boxtimes 2}) \le 11$ remains **open**; neither prong certified 10 nor built an 11-message POVM code.
  - **Prong 1 (Degree-3 / NPA-2 SDP):** Exact 392-param (389 free), 10-block (`max 24×24`, sum 112) + 2 degree-2 blocks (`50, 49`) SDP verified `38/38 PASS` (full `540×540` match `4.0e-13`). $m=10$ feasible (`p≈1/49`); $m=11$ **not excluded** (CLARABEL `NumericalError`; SCS at `p=0.0005` found near-feasible pseudo-moment with worst eig `-1.92e-9`, eq residual `3.82e-13`). Clique localizers for $A_i(Q), H-A_i(Q)$ are **proved structurally redundant at degree 3** (new clique constraints need degree-4 moments).
  - **Prong 2 (Gap Lemma):** Proved local bound $\psi(Q) := \|H^{1/2}-V_Q^{1/2}\|_2^2 \le d(Q)$ (valid for indefinite $R_Q$); **refuted** $\|R_Q\|_1 \le 2d(Q)$ via explicit `rank-1, d=2` witness (ratio `16.967`). PSD concavity lift gives only trivial $m \le n^2/4$.

---

## 4. Exact Vrana Affine-Cone Signature of Any Hypothetical Point with $\phi(C_7) < \vartheta(C_7)$ (`exp90`)
From Vrana (2019, Theorem 1.2) applied to $\{C_5, C_7, \overline{C_7}, C_9, \overline{C_9}, C_{11}, \overline{C_{11}}, \text{Pet}, \overline{\text{Pet}}\}$ with all exact co-homomorphisms ($\overline{C_7} \le C_5 \le C_7$, etc.) and strong-product bounds:

1. **Complement Squeeze:** Any $\phi \in \mathcal{X}(\mathcal{G}, \le)$ with $\phi(C_7) < \vartheta(C_7)$ must satisfy
   $$\frac{7}{\phi(C_7)} \le \phi(\overline{C_7}) \le \phi(C_5) \le 2.5.$$
   - At $\phi(C_7) = 3.29000$: $\phi(\overline{C_7}) \in [2.12766, 2.33333]$ (exceeds $\vartheta(\overline{C_7}) = 2.10992$ by $\ge +0.01774$; capped at $2.23607$ if $\phi(C_5) = \sqrt{5}$).
   - At $\phi(C_7) = 3.25884$: $\phi(\overline{C_7}) \in [2.14800, 2.33333]$ (exceeds $\vartheta(\overline{C_7})$ by $\ge +0.03809$; squeezed to $[2.14800, 2.23607]$ if $\phi(C_5) = \sqrt{5}$).
2. **Exact 7th-Vertex Curvature Asymmetry:** Because every proper induced subgraph of $C_7$ and $\overline{C_7}$ is perfect (anchored probabilistically via balanced $k$-fold constant-composition codes, per `9805c248`), **every** spectral point agrees identically on $P_6$ ($F(C_7, P_6) = \log_2 3 = 1.58496$ bits; $F(\overline{C_7}, P_6) = \log_2 2 = 1.00000$ bits). Moving from $P_6$ to uniform $u = (1/7,\dots,1/7)$:
   - **Lovász $\vartheta$** adds `+0.145207` bits on $C_7$ and `+0.077186` bits on $\overline{C_7}$ (sum `= log2(7/6) = 0.222392` bits, exact).
   - **All known non-$\vartheta$ points ($\bar{\chi}_f, \mathcal{H}_f^{\mathbb{F}}$)** add `+0.222392` bits on **both** $C_7$ and $\overline{C_7}$.
   - **Any point beating $\vartheta(C_7)$** must be **more concave than $\vartheta$ on the odd hole $C_7$** (jump `< +0.145207` bits, down to `>= +0.119396` at `3.25884`) while **less concave than $\vartheta$ on the odd antihole $\overline{C_7}$** (jump `> +0.077186` bits; at `3.25884`, ComplementDuality forces a **lower** jump bound of `>= +0.102996` bits, capped at `<= +0.160964` if $\phi(C_5)=\sqrt{5}$ or `<= +0.222392` unconditionally).

---

## 5. Refined Specification of the Two Genuine Open-Theorem Targets (`exp91`–`exp121`)

### Target (a): Direct $d \to \infty$ Additive Combinatorics & Optimal-Face Booleanity $\Phi_d$ on $\mathbb{Z}_7^d$
- **Verified High-$d$ Structure (`exp96`–`exp101`, `exp108`–`exp121`):**
  - **High-$d$ FFT overturns $d \le 3$ quasi-randomness (`exp108`, `exp111`):** The exp111 seeds (`d=4 (108)`, `d=5 (367)`, `d=6 (1109)`, `d=7 (3670, 3686)`) have **full $\mathbb{F}_7$-rank $d/d$** of heavy $b=1$ modes (`max|xhat| ≈ 0.67–0.74`; `b=1..3` Hamming shells carry `89–93%` of non-principal mass, not a single-coordinate 3-coset slab—§6 E2), though $b=1$ Parseval share migrates into $b=2,3$ as $d$ grows (`63.4% -> 24.2%`). The current d=6 record is M=1118 (§6 E3); the structural statements are not universal (R1–R2).
  - **Branch 1 (Bohr dichotomy) blocked (`exp109`–`exp113`):** Full-rank Bohr bias drops $\vartheta$ (`3.244/dim` at $\gamma=0.50$), but `d=4, M=95` (`3.122/dim`) flattens to `max|xhat| = 0.2987` and no quasi-random bound rules out flat $B_{\ge 1}$ spectra.
  - **Branch 2B (Optimal-Face Booleanity $\Phi_d, \Psi_d, E_{\text{edge}}$) — live $C_5$-vs-$C_7$ separation (`exp114`–`exp121`):** On $P_d(\rho)$ (`x >= 0`, `sum x = rho^d`, `B_0 = 0`, `y := 1_{0,1}^d * x <= 1`), $\Psi_d(x) := \frac{\sum y_v^2}{(2\rho)^d} = \Phi_d(x) + E_{\text{edge}}(x) \le 1$, with $E_{\text{edge}}(x) = 0 \iff \operatorname{supp}(x)$ is an independent set. On $C_5$, $(\Phi_d, \Psi_d, E_{\text{edge}})$ jumps to `(1, 1, 0)` at $d=2$. On $C_7$, all three move strictly away from Booleanity across $d=1,2,3$: $\Phi_d(\vartheta)$ shrinks `0.4918 -> 0.4328 -> 0.3705` (exact $\operatorname{TH}$ `0.3526` at $d=2$), $\Psi_d(\vartheta)$ shrinks `0.9497 -> 0.9197 -> 0.8858`, and $\min E_{\text{edge}}$ grows `0.4579 -> 0.4761 -> 0.5008`. Ablation (`exp119`) shows `x <= 1` is redundant under `(C1)+(C2)` and $\times 3 \pmod 7$ identifies `B_0`-avoiding dual subspaces with independent sets of $\overline{C_7}^{\boxtimes d}$ (where $1_H$ hits $\Phi_3 = 0.7453$ until `(C3)` kills it). Caution: $w(\chi) < 2^d$ on all of $B_{\ge 1}$ for $d \le 4$ (making $E_{\text{edge}}$ strictly concave), but $4^{d-1}\cdot 0.1981 > 2^d$ flips sign at $d \ge 5$ (`exp121`).
- **Missing Theorem:** Certifying $\Phi_d(\vartheta - \varepsilon) < 1$ (or $\Psi_d < 1$, or $\min E_{\text{edge}} > 0$) for all $d$—specifically beyond the $d=5$ $w(\chi) > 2^d$ sign-flip threshold—via a **non-degree-2** analytic or degree-4 (Lasserre-2 / 3-point) bound that couples physical-space positivity $x \ge 0$ with $y = 1_{\{0,1\}^d}*x \le 1$, since $\ell_\infty$, degree-2/Shor, and pure Fourier $g$-Parseval water-filling (`exp117`, `exp120`) are proved insufficient.

### Target (b): 5-Axiom Asymmetric Dual Corner $C(G)$ in Vrana's Cone
By Csiszár–Körner–Lovász–Marton–Simonyi (1990) and Vrana (2019), every anti-blocking spectral upper bound $F_C(G, P) = \min_{b \in C(G)} \sum_v P_v \log_2(1/b_v)$ is equivalent to a convex anti-blocking body family $G \mapsto C(G) \subseteq \mathbb{R}_+^{V(G)}$ satisfying:
1. **Validity:** $C(G) \subseteq \operatorname{STAB}(G)^\circ = \{b \ge 0 : \sum_{v \in I} b_v \le 1 \;\forall I \in \mathcal{I}(G)\}$.
2. **Kronecker Closure:** $C(G) \otimes C(H) \subseteq C(G \boxtimes H)$.
3. **Co-homomorphism Contravariance:** $f : G \le H \implies b \circ f \in C(G)$ for all $b \in C(H)$.
4. **$C_7$ Bulge:** $c \mathbf{1} \in C(C_7)$ for some $c \in (0.301417,\; 0.306858]$.
5. **$\overline{C_7}$ Shrink (Broken $\ell_2$-Bessel Symmetry):** uniform radius $c(\overline{C_7}) \le \frac{1}{7c(C_7)} < 0.473952$ (down to $0.46555$). *(Note: self-polarity $C(\overline{G}) = C(G)^\circ$ is **not** itself the blocker—a bulge on $C_7$ automatically polars to a dent on $\overline{C_7}$; $\ell_2$-Bessel symmetry between $E$ and $\overline{E}$ is the true blocker.)*
- **Pyramid Cap Reduction & Cross-Graph Pinches (`exp104`–`exp105b`):**
  - $\operatorname{STAB}(C_7)^\circ = \operatorname{conv}(\operatorname{CLIQUE}(C_7) \cup \{\frac{1}{3}\mathbf{1}_7\})^\downarrow$ is a single-apex pyramid over the 7-edge base $\sum w_i = 2$. Outside $\sum w_i > 2$, $\operatorname{CLIQUE}(C_7) = \operatorname{TH}(\overline{C_7}) = C(C_7) = \operatorname{STAB}(C_7)^\circ$ identically (zero width on 8/11 non-uniform rays).
  - Inside the cap, every $w = a\mathbf{1}_7 + \sum b_i(e_i+e_{i+1})$ ($a,b_i\ge 0, \min b_i=0, B=\sum b_i$) obeys $\Theta(C_7, w) \le \Theta(C_7)a + B$, so the minimal pyramid $K(r_0)$ survives **all** self-powers $C_7^{\boxtimes d}$ up to $r_0 = 1/\Theta(C_7)$ (sum $\le 2.148003$ vs. $\operatorname{TH}(\overline{C_7})$ at `2.109916`).
  - Cross-graph pinches on $r_0\mathbf{1}_7$ leave the bulge unobstructed: $C_7^{\boxtimes 2}$ (`3.162278`), $C_7 \boxtimes C_5$ uniform (`3.130495`), $C_7 \boxtimes C_5$ full $\operatorname{TH}(\overline{C_5})$ (`3.196558` via $n=(1,1,2,1,2)$), and all 7 off-diagonal orbits of $C_7 \boxtimes \overline{C_7}$ (`3.000000`). Only the diagonal $\Delta$ of $C_7 \boxtimes \overline{C_7}$ pins `3.317667` if $C(\overline{C_7}) = \operatorname{TH}(C_7)$.
- **Exact $P_\lambda$ Curve Anchor (`exp91`–`exp93`, `exp99`):** `F_STAB` is identically flat at `(1.58496, 1.00000)` (`-0.22239` below $H(u)$); `F_theta` has universal $\frac{1}{2}\lambda\log_2(1/\lambda)$ quartic-stiffness singularity with linear prefactor $1/\sqrt{6}$ on $C_7$ and splits `+0.22239` as `(+0.14521, +0.07719)`; `F_QSTAB` puts `+0.22239` on both.
- **Missing Lemma:** Any global $\otimes$-closed certificate guaranteeing $\sum_{i \in I} b_i \le 1$ that cancels the diagonal (unlike $T_G^{(3)}(c)$), breaks $E$-vs-$\overline{E}$ symmetry so $\omega(C_7)=2 < 3=\omega(\overline{C_7})$ shifts weight asymmetrically, and is strictly neither $\ell_2$-Bessel ($\to \operatorname{TH}(\overline{G})$) nor submodular subspace rank ($\to 2/7$).

### Other Open Benchmarks
- **Deciding $\alpha^*(C_7^{\boxtimes 2}) \in \{10, 11\}$ (Paused after DeepSeek `bf58fc3d`):** Still open (`10 <= alpha* <= 11`). Degree-3 NPA-2 found a near-feasible $m=11$ pseudo-moment (`-1.92e-9`) and proved clique localizers redundant at degree 3 (next step requires degree-4 moments); Gap Lemma $\sum_Q d(Q) \ge 9$ remains unproved after refuting $\|R_Q\|_1 \le 2d(Q)$ (ratio `16.967`).
- **Completed DeepSeek Run (`380d7f28`, `2026-12-20_optimal-face-booleanity/`):** Certified $\Phi_2(\vartheta)\le 157-38s-70s^2 = 0.767706 < 1$ via exact $\mathbb{Q}(s)$ RLT-2+Shor dual; local FW lower bounds $\Phi_4\ge 0.3278$, $\rho=3.30$ ($d=2,3$: `0.5758, 0.5467`); next genuine hurdle is symmetry-reduced **3-point / Terwilliger / Lasserre-2 SDP** at $d=4$ (breaking `exp127`–`exp128`'s 2-point LP wall).
- **Superadditive Pair Route (Mergen, Dec 16, 2026, author-site preprint pending independent validation):** $G_{14} = T(K_{3,3}) - a_0$ has exact $\vartheta(G_{14}) = 3.485246$, $\vartheta(\overline{G_{14}}) = 4.132312$ (`exp92`).

---

## 6. Round-1 144-agent tournament audit (2026-12-20)

Reviewed by the Pod 6 adversarial audit; full evidence, candidate verdicts, and
reallocation orders in
`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/SYNC_01.md`
and `…/MASTER_OBSTRUCTION_MAP_APPEND_01.md`.
Gate v6 was rerun fresh on all 135 candidate manifests: 34 formal passes,
**0 proof-verified survivors**, **no all-d Θ(C₇) bound and no corridor move**.
Gate-only passes are not theorems. The two Round-1 open proof obligations
(`P2-W04-CLOSEDWALK-FCC`, `P2-W22-MS-QUAD-47`) were both refuted in Round 2
under gate v7; see §7. Neither object is admitted to the spectral pool.

### E1 — Bucket 27 arithmetic erratum (line 46)

The displayed formula $(1-(3/7)^d)\vartheta(C_7)^d$ evaluates to
`8.985237, 33.642745, 117.065010` at $d=2,3,4$; the old printed values
`9.985, 34.643, 118.065` were each larger by exactly 1. The asymptotic
ratio-to-1 conclusion is unchanged.

### E2 — Fourier-description erratum (§5 Target (a), line 97)

The literal “88–93% mass in 3 consecutive cosets” is not a single-coordinate
3-coset slab. The slab maximum shares of non-principal mass are
`46.17%, 44.01%, 47.40%, 47.38%, 45.92%` for $(d,M)=(4,108),(5,367),(6,1109),
(7,3670),(7,3686)$; the `b=1..3` Hamming-shell reading gives
`92.78%, 91.61%, 90.25%, 89.73%, 89.37%`. Canonical `b=1` non-principal shares
are `63.4240%, 53.5650%, 35.3363%, 20.0494% (M=3670), 24.1865% (M=3686)`;
`max_{χ≠0}|x̂(χ)|/M` is `0.684613, 0.674063, 0.679184, 0.740581, 0.692482`;
heavy `b=1` counts are `34, 52, 70, 72, 70` with ranks `4/4, 5/5, 6/6, 7/7, 7/7`.

### E3 — Record-code correction (§5 Target (a) and Bucket 18 table)

**d=6 record is M=1118, not 1109:** two distinct 0-conflict independent sets
in $C_7^{\boxtimes 6}$ of size 1118 exist (intersection 718, union 1518,
rate $3.2216149645731527$). Verified d=8 records are M=12143 (rate
$3.2399682127669966$), M=12119, M=12111, all 0-conflict; M=10633 has stabilizer
order 49, rank 2, 217 cosets. The d=8 M=12127 claim has no explicit coordinates
and is not accepted. Exact rational floors
$\lfloor\vartheta(C_7)^d\rfloor$ for $d=1,\dots,7$ are
`[3, 11, 36, 121, 401, 1333, 4424]`. All are lower-bound benchmarks.

### R1 — Universal full-rank heavy-mode claim refuted

Exact 0-conflict linear-subspace counterexamples: d=5 M=343 rank 2/5 (93.46%
of the M=367 record); d=7 M=2401 rank 3/7 (65.14% of M=3686); d=8 M=2401 rank
4/8; d=8 M=10633 stabilizer order 49 (Fourier support rank at most 6/8);
d=8 M=10976 Fourier rank at most 6/8. These refute a universal structural
claim, not the capacity of the listed record codes.

### R2 — Universal heavy-peak/Bohr concentration refuted at record-like density

Exact 0-conflict flat-spectrum sets: d=4 M=103 (95.4% of 108), d=5 M=314
(85.6%), d=6 M=942 (84.9%), d=7 M=2746 (74.5%), with
`max_{χ≠0}|x̂(χ)|/M = 0.34790, 0.27199, 0.15184, 0.14908` (float64 DFT) and
zero non-principal modes above `0.5M`. This does not refute an all-larger-set
inverse theorem.

### R3 — Universal balanced/positive 1D-slice claim refuted

Embedding the verified d=7 M=3686 set as `{(0,v)}` into d=8 gives a 0-conflict
3686-set with six empty 1D slices; embedding d=6 M=1109 similarly into d=7
gives six empty slices. Larger records remain slice-positive (d=8 12143
max/min 1.4877; d=6 1109 max/min 44.875).

### Reviewed candidate-specific kills (not new general theorems)

* 16 gate-v6-passing Pod 2 tables and 2 gate-v6-passing Pod 1 tables are
  refuted or are non-spectral feasibility controls by explicit proof-level
  witnesses (Vrana axioms, tensor closure, or validity failures). Full ledger:
  `SYNC_01.md` §1 and `MASTER_OBSTRUCTION_MAP_APPEND_01.md` §C.
* Pod 3's 13 gate-v6-passing candidates are finite $d=4..7$ diagnostics on
  fixed records, not all-$d$ certificates or Θ bounds.
* Gate-only survivors not admitted: `P1A-W3-SPECIES1-THREE-AP-SURPLUS`
  (finite diagnostic); `POD1C-FINITE-POSET-ANSATZ` (finite-poset values, no
  global corner); `P2-W04-CLOSEDWALK-FCC` (global tensor closure unproved);
  `P2-W22-MS-QUAD-47` (global strong-product submultiplicativity unproved).

---

## 7. Round-2 reallocation audit (2026-12-20)

After SYNC_01, the two open obligations and four fresh transplants were
reassigned under `ROUND2_BRIEF.md`. Pod 6 reran gate v7 (added small-graph
co-homomorphism monotonicities) fresh on 50 manifests / 32 unique candidates:
independent agreement 50/50, 5 formal passes, **0 proof-verified survivors**,
no corridor move. Full detail: `SYNC_02.md`, `SYNC_02.json`,
`MASTER_OBSTRUCTION_MAP_APPEND_02.md` in the tournament campaign.

### E1_v7 — Gate v7 forces small-poset monotonicity values

Verified co-homomorphism maps on complements:
`P3<=Kbar_2` `[0,0,1]`, `C4<=Kbar_2` `[0,0,1,1]`, `P6<=Kbar_3`
`[0,0,1,1,2,2]` (also `[0,0,2,2,1,1]`), `P6<=C7` `[0,0,2,2,4,4]`
(also `[0,0,4,4,2,2]`). With the Kbar anchors and independent sets in P3, C4,
P6, every spectral point is forced to `φ(P3)=φ(C4)=2`, `φ(P6)=3`.

### E2_PO1 — `P2-W04-CLOSEDWALK-FCC` refuted

Independent LP gives `φ(P3)=2.4369773604518072`, `φ(C4)=2.068510089292281`,
`φ(P6)=3.373720863910995`, `φ(C7)=3.278602262107158`, violating all four v7
monotonicity checks above. Tensor closure is independently false: on C7⊠C7 the
exact rational witness has weight `40729/40000=1.018225>1` (and the algebraic
witness `1+4(W−1)^2>1`, `W=19^3/51^(223/100)`); C9⊠C9 has uniform weight
`(8/9)w0^2=1.01299219…>1`; C17⊠C17 has weight `17/16=1.0625>1`. All
underlying J sets are exact zero-conflict independent sets. The candidate is
not a spectral point.

### E3_PO2 — `P2-W22-MS-QUAD-47` refuted

`P6` and `Kbar_3` are co-homomorphism equivalent, forcing `φ(P6)=3`, but exact
Fraction KKT/support enumeration gives `q(P6)=61/201`, so
`φ(P6)=201/61=3.295081967213…>3` (exact gap `18/61`). Witnesses
`x=(61,0,49,21,21,49)/201` and `(49,21,21,49,0,61)/201` both attain `61/201`.
Validity `φ≥α` is intact; the failed axiom is monotonicity.

### E4_T1 — auxiliary-polynomial no-gos

Matrix-valued auxiliary polynomials give an explicit F7 design with d=1
block-convolution matrix rank 7, hence all-d rate `(7/2)^d=3.5^d>ϑ(C7)`,
matching closed fractional Haemers `H_f^F(C7^d)=(7/2)^d` (Bucket 16). For
k≤5 variables the total-degree slice-rank rate is
`≥ Γ₇(4/5)=3.4310782149>ϑ(C7)`. The `p1b-w1` claimed partition-rank floor has
a proof gap (`rank(M)≤prank(T)` is invalid in general) and is not certified.

### E5_T3 — positive hard-core / annealed monotonicity no-go

`I_Cbar7(λ)=1+7λ+7λ²` and `I_C5(λ)=1+5λ+5λ²`, so
`I_Cbar7(λ)−I_C5(λ)=2λ+2λ²>0` for every `λ>0`. Positive hard-core/annealed
log-partition functionals therefore violate monotonicity `Cbar7≤C5` for all
λ>0. All 18 T-3 candidates fail v7.

### Residual blockers after Round 2

* `POD1C-FINITE-POSET-ANSATZ` passes the numeric gate formally but has no global
  C(G) definition/closure proof; 8 co-hom tests remain inconclusive.
* T-2 (0/6 pass v7), T-1 (no candidate), T-3 (0/18 pass v7), T-4's three
  Species-1 gate-only diagnostics have no all-d proof; `p1b-w1` Theorem 1 is
  uncertified. The certified corridor remains
  `3.258840066218353 ≤ Θ(C7) ≤ 3.3176672073940954`.

---

## 8. Buckets 29–37 — Integrated 144-Agent Hard Sync Barrier Synthesis (`SYNC_01`, 2026-12-20)

Integrated from `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/MASTER_OBSTRUCTION_MAP_APPEND_01_AGY.md` and `SYNC_01_AGY.md` (144/144 agents completed via `run_workflow`; `265` submissions, `254` manifests, `23` `sync_01_inventory` gate passes = `12` unique IDs + `24` Python-3.15 v7 reruns, **0 proof-verified survivors**, `escalation_triggered: false`, **`21/21` standalone pure Lean 4.32.2 modules passing with zero `sorry`**, **`276/276` Pod 4 witnesses double-verified**).

| Bucket / Engine | Specific Constructions Tested | Exact $C_5$ / $C_7$ Result | Exact Obstruction / Closure |
|---|---|---|---|
| **29. Non-Hermitian CB / Paulsen $\gamma_2$ / Haagerup Tensor Norm / $\mathcal{N}_{p,q}$ / $M_k$-Amplified Schur & Kosaki Collapse** | Asymmetric $(P,Q)$ Schur-dilation, Haagerup `R,C,R+C,R∩C` (`S_1, S_2, S_inf`), DSW, Paulsen $2\times 2$ $\gamma_2$ & non-CP $\mathrm{BP}(2,n)$, $M_k$-amplified Schur, $\mathcal{N}_{p,q}$ square, Haagerup–Kosaki $L_p^{(\theta)}(D)$, Cycle-29 `gamma_2` audit (`p1_os_w1..w3`, `p2_w01..w04,w08,w20,w22`) | `S_inf` hits $\vartheta$ on `C_5, C_7, Cbar_7` then breaks Gate 1: `C5_sq=7.725425`, `C7_sq=19.647475`, `C7 x Cbar7=19.647475` (exact closed form $q^2(\cos(\pi/q)-\tfrac12)$); `gamma_2(H_4)/gamma_2(H_2)^2=1.0`; `62` dual-solver `CLARABEL` vs `SCS` checks (`max_diff=3.731e-7`) | **Proved/exact:** Paulsen `P2`/`BP(2,n)` = $\operatorname{TH}(\overline{G})$, $M_k$-amplified Schur collapses to $\vartheta(G)$ via unital compression, $\gamma_2$-gap $\equiv\vartheta(G)$ via Schur Product Theorem, $\mathcal{N}_{p,q}$ square $=\vartheta$ on VT graphs, Kosaki $L_p^{(\theta)}(D) \ge \vartheta$ via entrywise-nonneg $B^*$ (and `B_5^*` unique over $\mathbb{C}^{5\times 5}$). Cycle-29 computed $\|M\|_{\mathrm{op}}$ instead of $\gamma_2(M)$. *(Numerical: blockwise squaring breaks PSDness `-0.999792`.)* |
| **30. Signed/Chiral/MPS Clique & $P_3$ $k$-Tensor Diagonal-Slice Haemers Floor, $\mathcal{M}^k$ Collapse, $\mathrm{minrk}_{\mathrm{tdet}}$, & Hasse-Multiplicity CLP/CNS** | Non-circulant signed `Clique3`, OBC 1D MPS 3-tensors, nilpotent `r=2` `P_3`, cyclic 4-tensors, $\mathcal{M}^k$ finite-bond reps, $\mathrm{minrk}_{\mathrm{tdet}}$, signed tropical $\mathrm{rk}_{\mathbb{TS}}(I_m)$, Stepanov Hasse-multiplicity CLP ($s=2..4$) & CNS (`p1_ag_w2,w3`, `p2_w05..w09,w15`) | Non-circulant `Clique3` achieves rank `(4,4,4)` on $C_7$ (`(3,3,3)` on $C_5,\overline{C_7}$); MPS mode-2 rank drops `7 -> 5` (`F=6.257325`); nilpotent `P_3` hits `3.5`; `C_7` $\mathbb{F}_7$ `min_D` = `6` (`ind`), `8` (`non_p3`), `10` (`non_clique`); `m=2,s=4` $\Gamma_{28}(16/3)/2=7.846773$ | **Proved/exact:** Diagonal slice $M_{ij}=T_{i,j,\dots,j}$ embeds an $n\times n$ (or $r$-block) Haemers matrix in every flattening and middle cut $F_{12\|34}$, locking rate $\ge \mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2$. Commuting-idempotent diagonalization collapses $\mathcal{M}^k$ reps to `{0,1}` scalars (`2/14` proper $S_3$-ideals $\otimes$-closed). Unconditional $\mathrm{minrk}_{\mathrm{tdet}}(C_7) = 4$; $\mathrm{rk}_{\mathbb{TS}}(I_m)\le \lceil\log_2 m\rceil+1$; all multiplicity-CLP/CNS bounds stay $>3.5$. *(Numerical: `31/31` cyclic 4-tensors $\mathrm{SL}_n^4$-semistable at $F=n$.)* |
| **31. Ordered Degree-3 & Intermediate $H \le S_4$ Degree-4 Factorization Gauge Dichotomy** | Ordered $\otimes_{\mathrm{ord}}$ degree-3 cones (`K_cap`, `P12_bool`, `A2_zsum`, split-3) and full $H \le S_4$ degree-4 subgroup lattice (`J4`, `D2`, `swap_23`) (`p2_w09, w10`) | `A2_zsum`: `+655.708` vs `-45.0` on $I_5\subset C_5^{\boxtimes 2}$; `swap_23`: `C5_sq = 1.18e6`, `C5=2, C7=3, Cbar7=2` | **Proved:** $\mathcal{C}_{\text{split-3}}$ fails $\otimes_{\mathrm{ord}}$; any $\otimes_{\mathrm{ord}}$-closed relaxation containing $\mathbf{1}_I^{\otimes 3}$ is supermultiplicative; free 3-partite SOS collapses to $\bar{\chi}_f$. Every bipartition-preserving $H\in\{\{e\}, S_2\times S_2, B_2, \mathrm{cross}_{V_4}\}$ forces $c=0$ in `J4` and collapses to $\vartheta(G)$ in `D2`; crossing `swap_23` restores Bucket 6's Kronecker blow-up. |
| **32. Non-Self-Dual Homogeneous/Power/Exp Cones, Octonionic/Associative Algebras, & QI Monotones** | Vinberg $(V_5,V_5^*)$, $V(m,r)$, $K_\alpha, K_{\exp}, \mathcal{DD}_\alpha$, Jordan-free $M_r(\mathbb{R})/M_r(\mathbb{R}_+)$, octonions $\mathbb{O}$ & $H_2(\mathbb{R})^{\otimes 2}$, Max-Rains, $\mathcal{FW}_2^*$, `DD*`, $\mathcal{LOC}^{(0)}$, `WH`, `K_l1/linf`, `LN_2` (`p1_qi_w1..w3`, `p2_w13..w16`) | Exact $\frac12 U\overline{U}^T=I_4$ gives $\mathrm{minrk}_{\mathbb{O}}(\overline{K}_4)=2$; Max-Rains $=\vartheta$ (gap $\le 8.88\mathrm{e}{-16}$); $\mathcal{FW}_2^*$ (`=2\times 2`-PSD) gives `(17, 41, 35)`; true `DD*` $=2$ on all non-empty graphs; $\mathcal{LOC}^{(0)}$ odd cycle $=(4k^2-2k-1)/(4k-3)$ (`29/9` on $C_7$) | **Proved/exact:** Vinberg biorthogonal trace pairs lock $\|X-Y\|_F\le\sqrt{2\varepsilon}$; associative idempotent-positive traces collapse to Haemers or $\bar{\chi}_f$; Max-Rains dual witness $W=|\Phi_+\rangle\langle\Phi_+|$ locks $\exp(R_{\max}(\rho_{X_{\mathrm{th}}}))=\vartheta(G)$; primal $\otimes$-closed cones $\subsetneq\mathcal{PSD}$ (`LOC^(0)`, `FW_2*`, `Diag_PSD`) are **supermultiplicative**; `WH_dual`, `DD*`, `L_{d,p}`, $\sqrt{\mathrm{LN}_2}$ fail $\overline{K}_m\ge m$. *(Numerical: `SAGE-3` `C7=3.80` fails Gate 1.)* |
| **33. Banach Ideal Sign-Flip Pinching / Pietsch $\pi_p$, Nonlinear $p$-Hoffman / Lumer–Bauer, Continuous-Torus Rearrangement, & Hyperbolic Pencil Lock** | Pietsch $\pi_p:\ell_r\to\ell_p$, $D_\sigma$-invariant direct fitting norms, $p$-Laplacian Hoffman $\Phi_p^{\mathrm{Hof}}$, Lumer–Bauer $r_p(B)$, torus Riesz/Steiner/Barthe/Talagrand-$T_2$, real-spectrum hyperbolic fitting $\det(tI-M)$ (`p1_sl_w2,w3`, `p2_w12,w21,w22`) | $\pi_1(H_2)=4, \pi_1(H_2^{\otimes 2})=16$ (breaks Bucket 4 Hadamard wall); Cube-Zador vs Talagrand $T_2$ gap **`4435.60x`** at $\vartheta(C_7)$ (`500.25x` at $C_5$); Barthe limit `3.5`; $p$-Hoffman $p=6$ gives `3.248285 < 3.258840` | **Proved/exact:** Sign-flip pinching $\alpha(I_n)\le\alpha(A)$ locks every $D_\sigma$-invariant norm at $\ge n$; $\pi_p$-Haemers $\ge n$ and $\pi_p$-Lovász $\ge\vartheta(G)$; real symmetric $r_p(B)\ge\lambda_{\max}(B)$; girth-5 odd power sums lock $\lambda_{\max}(M)\le\sqrt{5}$ on $C_5$; Riesz `K_0` decays `0.588726^d` (wrong direction) and Steiner caps at `3*3.5^{d-1}`. *(Numerical: odd power-sum conjecture hits $1+\sec(\pi/(2k+1))$ to $\le 2\mathrm{e}{-14}$ on $C_7,C_9,C_{11}$; open for all $k\ge 3$.)* |
| **34. Non-Perturbative Hard-Core Cluster Expansions, Pirogov–Sinai Neutral Flips, Kikuchi/Bethe/TRW/GTZ, & Bethe–Hessian Instability** | `KP`/`Dob`/`FP`/Shearer expansions, odd cumulants $U_{2m-1}$, Vieta $N/R_u$, $F_\lambda$, Bohr Pirogov–Sinai contours, Bethe/Möbius-Kikuchi/TRW/GTZ, Bregman–Minc, Bethe–Hessian (`p1_sm_w1..w3`) | $\lambda_{\min}(\rho_d) > \lambda_u(3^d-1)$ for all $d\ge 3$ (`1.031x` at $d=3$ to `4.339x` at $d=7$); $c_1\dots c_4$ identical on $C_5^d,C_7^d$, $\Delta c_5=-(53^d-51^d)/10$; $N_0(d)=5^d-3^d$ (`34.72x` $|I_0|$ at $d=7$); $F_\lambda$ breaks $C_5^2$ for $\lambda>57.911386$; `kikuchi_d7_lam100=0.019407<0.020612` | **Proved/exact:** High-fugacity `d>=3` sits past the uniqueness threshold $\lambda_u$; finite-order Mayer coefficients are blind to wrapping 7-cycles; zero-energy neutral flips (`5^d-3^d`) and `delta_c=0.019251` kill Bohr Peierls contours; Bethe/TRW/GTZ fail Gate 1 (`C7xCbar7: 24.5>12.25`); Kikuchi underestimates $Z$ on $\overline{C_7}, C_7^2, C_7\boxtimes\overline{C_7}, C_7^7$; Bethe–Hessian unstable for all $d\ge 4$. *(Numerical: staged contour percolation `100%`.)* |
| **35. Kelley–Meka Diagonal-Spike Dominance, Cube-Packed `M2(J)` KKT Floor, Lovász Shell-1 Bump, & Constant-$r$ $P_d(\vartheta)$ Collapse** | All-$p$ KM spectral positivity, diagonal-subtracted $g_I(0)^p/N$, cube-packed $M_2(J)$ KKT with $B_0=0$, Schoen–Shkredov $E_k(A)/E_k(S)$, Lovász Shell-1 bump, 4-AP step avoidance (`p1_ac_w1..w3`) | $p=3$ diag-subtracted LB negative for all $d\ge 3$ (`-0.5725` at $d=3$ to `-6.6994` at $d=7$); `M2(J)` KKT (`B_0=0`) is `541.1x..2968.1x` below $(3/7)^d$ (`d=4..7`); $\gamma(C_7)=1.692021$, $\gamma(C_5)=1.381966$; $4\vartheta/7=1.895810<2$ | **Proved/exact:** Odd-$j$ diagonal deficits grow as $(7/\vartheta)^d=2.109916^d > 2$, overwhelming KM positivity before $p_{\mathrm{KM}}$. On fractional $P_d(\vartheta)$, constant $r(z)\equiv M^2/N$ satisfies $B_0=0, \hat r\ge 0, \mu_B\cdot r < 2^d M$, locking pure autocorrelation/$E_k/L^p$ bounds at `1.0`. Step-`{-2,0,2}^d` 4-AP avoidance is implied by independence (`3*{0,2,5}={0,6,1} mod 7`). |
| **36. Asymmetric Entropic / Rényi / Tilted-Dual / Polar-Paired Reciprocal Law & Differential $P_\lambda$ Splitting** | `F1–F7` (`F5_polar_KL`), anti-S tilted-exp dual, quantum Rényi spectrum $\min 2^{H_\alpha(M/n)}$, differential $P_\lambda$ curves (`p1_sl_w1`, `p2_w19, w23`) | `F5_polar_KL` fails `C7_sq` (`10.807918 > 10.674872`); anti-S tilted-exp fails all 3 Gate 1 products; differential `t_7=-0.05` violates Vrana Prop. 4.2 at $\lambda=0.05$ (`D=-5.24e-5<0`) | **Proved/exact:** Stiffness-exponent duality $\gamma_C(C_7)+\gamma_C(\overline{C_7})\ge 1$; polar-paired reciprocal law $(f(C_7^2)/f(C_7)^2)(f(\overline{C_7}^2)/f(\overline{C_7})^2)=1$; single-vertex deletion `F2` locks to `7/2`; barycentric VP–TH–STAB fails $C_5^2$ by $t\log_2(5/4)>0$; $\min_M 2^{H_\alpha(M/n)}\ge\vartheta(G)$ for all $\alpha\in[0,\infty]$. |
| **37. Bare-Axiom Poset Non-Pinning, Cross-Graph Pinch Ceiling (`Petbar`), & Gate-v7 Kills of Candidate Traps (`p2_w11`, `P2-W04`, `P2-W22`, 4-walk MS)** | Core-7/Ext-11 pair LPs, all 61 maximal orbits across 7 cross-graphs, 4-walk MS `c=0.75`, `p2_w11` $T_7(1.75)$, `P2-W04-CLOSEDWALK-FCC`, `P2-W22-MS-QUAD-47` (`p2_w04,w07,w11,w17,w18,w22`, `p6_lead`) | Exact $\overline{\mathrm{Pet}}$ pinch **$1+\sqrt{5}=3.236068$** (`gap=4.44e-16 < 3.258840`); `P2-W22` exact `phi(P_6)=201/61=3.295082 > 3`; `p2_w11` `P_6=3.266140 > 3`, `Cbar_7>C_5` (`+0.117851`), `Cbar_9>Cbar_7` (`+0.179081`); `P2-W04` `P3=2.436977, C4=2.068510, P6=3.373721`; 4-walk MS `d>=3` Hessian `-0.000125` | **Proved/exact:** No cross-graph $H\ne\overline{C_7}$ pinches $C_7$ up to $\Theta_{\mathrm{LB}}$ (`Petbar` is the exact runner-up at $1+\sqrt{5}$); `P_6\Leftrightarrow\overline{K_3}` forces $\phi(P_6)=3$, refuting `P2-W22` (exact `Fraction` KKT `x=(61,0,49,21,21,49)/201`), `P2-W04` (4 v7 fails), and `p2_w11` (`a=1.75`, also graph-level `C_7^2` excess `+1.762857`, `C_{19}` uniform `8.956686 < 9`). *(Open falsifier: `p2_w11` tensor-power `a_crit(d)` shrinks `1.8608->1.8027->1.797->1.782` for `d=1,2,4,5`; `d>=7` unchecked.)* |

### Verified Errata & Benchmark Closures from `SYNC_01`
- **Closure of §6 E3 missing-coordinate note (`d=8 M=12,127`):** Pod 4 (`p4_lead`, `276/276` exact double-method pass) supplies **two non-isomorphic, maximal, zero-conflict `d=8 M=12,127` independent sets** (`p4_w12:witness_d8_12127` and `p4_w15:witness_d8_p4tail_12127`, pairwise intersection `463`, distinct sorted 1D-slice histograms, `0` uncovered vertices in `Z_7^8`).
- **Stronger R2 flat-spectrum anti-Bohr witnesses (`p4_lead`):** `d=4 M=103: max|xhat|/M=0.268954` (was `0.34790`), `d=5 M=315: 0.190114` (was `0.27199`), `d=6 M=980: 0.101817` (was `0.15184`).
- **Exact rational upgrade to Bucket 16 (`p1_sl_w1`):** 10-row `Fraction` certificate proves $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}) = 7/3$ directly from `A21.2(u,v)` + submodularity + monotonicity.
- **Exact solver-discipline confirmation (`p6_w03`):** `SCS` reported `status='optimal'` on `12` infeasible fixed-`t` duals (`min_eig = -1.742e-9, -2.908e-9`); under `1e-3..1e-6` scale disparity, both `CLARABEL` and `SCS` falsely returned `optimal` on infeasible LMIs.
- **Exact `indicator_fp_degree` transpose fix (`p1_ag_w2`):** `C_5^4` nonlinear keyed-flat true $\mathbb{F}_5$-degree is `10/16 (70 nz)` (not `15/16`); `C_7^4 M=108` is `2063/2095 nz` (full degree `24/24` unchanged).
- **Exact algebraic irrationality note (`p6_lead`):** in $\mathbb{Q}(\rho)$ ($\rho=2\cos(\pi/7)$), $\vartheta(C_7)^d$ has 3 distinct Galois conjugates for all $d\ge 1$ (checked $d=4..7$), so $|I|=\vartheta(C_7)^d$ is never an integer.
