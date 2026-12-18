# Stage 2 Red-Team Synthesis & Falsification Audit — Door `UB-2`

**Synthesizer:** `redteam_ub2` (Stage 2 Red-Team Synthesizer & Falsification Auditor — Door `UB-2`)  
**Target:** $\Theta(C_7) \in [3.258840066218353,\, 3.317667207395]$ (`Wave26Lower.lean`, `LovaszC7.lean`, `CubicBounds.lean`); complement $\Theta(C_7^c) \in [2.036699207167477,\, 2.109916264]$ (`ComplementLower.lean`); `W32.3` necessity lock ($\Phi(C_5)=\sqrt{5}$, $\Phi(C_7^c)\in(2.109916264, \sqrt{5}]$, $\Phi(C_7) < 3.3176672074$).  
**Inputs Audited:** All 4 `UB-2` Stage 1 position papers (`ub2_nonlinear_complexity`, `ub2_variational_physics`, `ub2_asymptotic_spectrum`, `ub2_quantum_information`), `recon_walls_lean.md`, `recon_openai_math.md` (+ direct inspection of `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/{intro.tex,prices.tex}`), `redteam_r1/synthesis.md`, and `ShannonC7/*.lean`.  
**Compute Discipline:** 100% CPU-only (`/home/callard/shannon/.venv/bin/python`, `OMP_NUM_THREADS=4`), zero `/tmp` usage, zero repo edits.

---

## Executive Verdict

**Door `UB-2` currently has ZERO concrete, non-tautological Stage 3 candidates passing both $\boxtimes$-submultiplicativity and `W32.3`.**

1. **All 32 Stage 1 Blackboard No-Go Theorems (`2.1–2.7`, `Traps 1–10`, `K1–K8`, `(F1)–(F7)`) are sound and mutually consistent** (with two minor numerical/exponent polishes documented in §1).
2. **Audit 1 ($\Phi^{(k)}_{\mathrm{COP},\beta}$) is CLOSED:** Pure bounded-$k$ copositivity gives $\Phi^{(k)}_{\mathrm{COP},0}(G) = \alpha(G^{\boxtimes k})^{1/k}$ identically (`3.162278` on $C_7$, `2.000000` on $C_7^c$ at $k=2$; `2.154435 < sqrt(5)` on $C_5$ and `3.207534` on $C_7$ at $k=3$), failing $\Theta$-soundness, $\boxtimes$-submultiplicativity, and `W32.3`. Replacing $\mathrm{COP}_{n^k}$ by $\mathrm{PSD}_{n^k} + \mathrm{NN}_{n^k}$ (`COP_0`) collapses identically to **$\ge \vartheta'(G^{\boxtimes k})^{1/k} = \vartheta(G)$** for all $k \ge 1$ (`c7_pow_schrijverTheta_eq`). No finite-$k \to \infty$ non-conic lifting lemma exists.
3. **Audit 2 (Dual Convex-Corner $\Phi_{\mathrm{OL}}$ / $\Phi_{\mathcal{A}}$) is UNINSTANTIATED (`[GAP-UB2]` / `[GAP 2]`):** While `ConicSubmultCollapse.lean` + `ConvexCornerAndQuad113Reduction.lean` + `vrana_vt_simplex_collapse` do not rule out an abstract $\otimes$-closed convex corner $B(G) \subseteq \mathrm{STAB}(G)^\circ$ outside $\mathrm{TH}(\overline{G})$ (indeed one exists iff $\Theta(C_7) < \vartheta(C_7)$ by Strassen–Zuiddam Theorem A), neither `Phi_OL` nor `Phi_A` provides an explicit, $\otimes$-closed single-letter condition separating $B(C_7)$ from $\mathrm{TH}(\overline{C_7})$ without collapsing to $\tilde{W}-J \in \mathrm{COP}$ (killed by $Z_{E_2}$ pullback) or tautological self-power $\Theta(G)^{-1}$ (which is **not $\otimes$-closed**).
4. **Audit 3 (Non-tight CVZ $\Phi_\theta^{(m)}$, $r \ge 4$ non-circulant) is PROVED CLOSED ($\forall m \ge 2, \forall r \ge 1, \forall \theta \in \Delta_m$):** Combining Schur–Weyl isotypic decomposition + Brion/Kempf–Ness (`\limsup_d sr(T^{\otimes d})^{1/d} \le F_\theta(T)`) with `HigherOrderPartitionRank.lean` + `StructuralBounds.lean` + Bukh–Cox fractional Haemers multiplicativity (`arXiv:1802.00476`) proves $\Phi_\theta^{(m)}(C_5) \ge 2.5 > \sqrt{5}$ and $\Phi_\theta^{(m)}(C_7) \ge 3.5 > \vartheta(C_7)$ unconditionally—killing `ub2_nonlinear_complexity`'s sole surviving candidate (Kill-Switch K1/K2) in agreement with `ub2_asymptotic_spectrum` K1.
5. **Audit 4 (`9/4` `thm:extension` + Fano associator + multi-copy minimax) is CLOSED:** Direct inspection of `prices.tex` confirms `thm:extension` requires an already-valid base price beating $\vartheta(C_7)$ (on $(\mathcal{G},\sqcup,\boxtimes)$ it is equivalent to Zuiddam's $\min_{\Phi \in \Delta(\mathcal{G})} \Phi(C_7) = \Theta(C_7)$); $G_2$ Fano and $C_7^c$ associator 3-tensors are Kempf–Ness semistable (`F_(1/3) = 7.000000`), failing `W32.3`.
6. **Strategic Recommendation:** Terminate Stage 3 compute on the closed/uninstantiated `UB-2` single-letter targets and **redirect `UB-2` theoretical/computational bandwidth into Door `UB-1`** (fixed-target $\mathbb{Z}_7^d$ hard-core + multi-axis odd-7-cycle frustration), importing `Signed-tensor-densities`'s 2D coordinate-rectangle sweeps + Möbius encounter centering and `Exponential-PSD-rank`'s $\Omega(d)$-block mod-2 Tseitin holonomy.

---

## Part I: Cross-Examination & Consolidation of the 32 Blackboard No-Go Results

Every eliminated family across the four `UB-2` position papers was audited for logical soundness, mutual consistency, and Lean 4 alignment.

| Source Paper | Eliminated Class | Exact Obstruction / Counterexample | Audit Status & Notes |
|---|---|---|---|
| `ub2_nonlinear_complexity` §2.1 | Non-clique symmetric $m$-forms & ordered-walk PSD $Q-J^{\otimes k}\succeq 0$ | Passing to $D=m!$ ($S_m$-indexed coordinates $w_\sigma^{(i)}=u_{\sigma(i)}$) creates an indep. set of size $m$ with non-diagonal support $\implies$ clique poly (`Wall 18`); ordered non-edge forces $Q_{(u,v),(u,v)}=0 < 1$. | **SOUND** |
| `ub2_nonlinear_complexity` §2.2, `K4`, `Trap 6` | RKHS, multi-channel $\prod \langle x_u^{(a)},x_v^{(a)}\rangle$, poly lifts $\bigoplus \alpha_r u_v^{\otimes r}$, Clifford/quaternionic | Tensorizing $\tilde{u}_v = \bigotimes_a x_v^{(a)}$ or realification / singular projection collapses to Lovász $\vartheta$ (`Wall 1`, `Cl(0,6)\cong M_8(\mathbb{R})`). | **SOUND** |
| `ub2_nonlinear_complexity` §2.3, `Trap 6`, `K6` | Associative $R$-zeroing ($f_u f_v=0$), poly-eval fitting, exterior subspaces | Rank $\le \min(\dim R, \binom{r+k-1}{k})$ or projective rank $\xi_{\mathbb{F}} \ge \mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5$ (`AsymptoticSpectrumProbe.lean`, `HigherOrderPartitionRank.lean`, Bukh–Cox). | **SOUND** |
| `ub2_nonlinear_complexity` §2.4 | $\mathbb{Z}_2$-graded Krein super-inner products | Explicit $\mathbb{R}^{2\|1}$ counterexample: $u_1=(1,0;0)$, $u_2=(0,\sqrt{2};1)$, $c=(1,M;M) \implies \langle u_2,c\rangle_{\mathrm{super}} = (\sqrt{2}-1)M \to \infty$ (breaks Bessel). | **SOUND** |
| `ub2_nonlinear_complexity` §2.5, `Trap 1`, `K6` | Non-Hilbert $\ell_p$ ($p\ne 2$) & biorthogonal $L_p$ handles | Kwapień obstruction ($C_p^d \to \infty$); Walsh–Hadamard $N=4,p=1$ gives $\|T_I e_0\|_1 = 1.5 > 1$; disjoint supports $\to \bar\chi_f = 3.5$. | **SOUND** |
| `ub2_nonlinear_complexity` §2.6 | Permanent / determinant complement fitting | Fails monotonicity when signed ($\mathrm{Per}\begin{pmatrix}1&-1\\1&1\end{pmatrix}=0<1$) and $\otimes$-multiplicativity ($\mathrm{Per}(J_2\otimes J_2)=24\ne 4$). | **SOUND** |
| `ub2_nonlinear_complexity` §2.7, `Trap 7`, `K1` | Minimal/circulant/semistable CVZ 3-tensors & Euclidean prices $F_S$ | Verified: $3\times 3\times 3$ tight $i+j+k=2$ gives $F_\Delta = 2.755105 > \sqrt{5}$; $W\oplus 1$ gives $2.889882 > \sqrt{5}$; $\mathbb{Z}_5$-circulant $\ge 2.8446 > \sqrt{5}$; `8,141` $4\times 4\times 4$ tight $\ge 3.468326$. **Tension with §3.1 resolved in Audit 3:** all $r,m,\theta$ collapse to $\ge 2.5$ ($C_5$) / $\ge 3.5$ ($C_7$). | **SOUND & SUPERSEDED BY AUDIT 3** |
| `Trap 2` | $L_\infty$-bounded orthonormal vectors ($\|f_v\|_\infty \le 1$) | Regular Hadamard $H_4^{\otimes d}$ saturates $\|f_v\|_\infty = \|c\|_\infty = 1$ with $\langle c,f_v\rangle = 4^{-d/2}$, collapsing to $\vartheta$. | **SOUND** |
| `Trap 3`, `K6`, `(F5)`, `K8` | Beckner / Markov $\ell_p \to \ell_q$ norms & Level-$k$/reverse hypercontractivity | For $p\le q$, $\|M\|_{p\to q}$ gives $|I|^{1/q-1/p}\le 1$ (wrong direction) or $n^{1/q-1/p}$; for $p>q$, $H_2\otimes H_2$ is supermultiplicative; $(I+A_G)^{\otimes d}$ is tautological; reverse HC fails at $\mu \sim 0.465^d$ and $I_5$. | **SOUND** |
| `Trap 4` | Cone-restricted $L_4^+ \to L_2$ norms ($f\ge 0$) | Breaks submultiplicativity via non-product state $F=I_2$. **Numerical polish:** at $c=-0.15$ ($M=I-0.15 A_{K_2}$), $\|M\|_{4\to 2}^2 = 1.0112^2 = 1.0225 < 1.2672 = \|M^{\otimes 2}\|_{4\to 2}$ at $F=I_2$ (exact direction confirmed). | **SOUND (values polished)** |
| `Trap 5`, `K2`, `(F1)–(F3)` | Single-copy cq-channel Sandwiched/Petz Rényi, Holevo, Sibson, $C_{EA}$ | Sion minimax + Uhlmann collapses $\alpha \ge 1/2$ to $\ge \vartheta(G)$; on $C_5$, Lovász umbrella gives $e^{S_1} = 2.917498 > \sqrt{5}$, $e^{S_2} = 2.834576 > \sqrt{5}$, and Schur-concavity forces $e^{S(\bar\rho)} \ge 2.604205 > \sqrt{5}$. | **SOUND (verified)** |
| `Trap 8` | $\mathrm{CP}/\mathrm{COP}$ bilinear certificates ($\tilde{W}\in\mathrm{CP}, \tilde{W}-J\in\mathrm{COP}$) | $\tilde{W} \succeq 0 \implies \lambda_{\pm 3}(\tilde{W}_{C_7}) \ge 0$, while $\mathbf{1}^T(\tilde{W}-J)\mathbf{1} \ge 0 \implies d+2w_1 \ge 7$, forcing $\tilde{W}_{00} \ge \vartheta(C_7)$. | **SOUND** |
| `Trap 9`, `K3` | Veronese degree-4 SOS & $k$-loop Krein traces | `Tier1a` (`tier1a_c7_pow_4q_exact_collapse`), `Wall 7` (7-mode 3-waves), `Wall 18` edge-sparing clouds. | **SOUND** |
| `Trap 10` | Symplectic Gromov width (`087`), $U(1)$ Kuramoto, partition function $Z_G(\beta)$ | $c_{\mathrm{Gr}}\equiv 4$ is graph-independent; $\cos(\theta_u-\theta_v)$ is rank-2 PSD; $\frac{1}{\beta}\ln Z_G(\beta)$ fails $\boxtimes$ on $C_5^2$. | **SOUND** |
| `K5` | Graph-functor lifts $\vartheta(\mathcal{L}_k(G))^{1/k}$ | Entangled $I_5 \subset C_5^{\boxtimes 2}$ breaks $\mathcal{L}_2$ submultiplicativity or misses $\alpha(C_5^2)=5$. | **SOUND** |
| `K7`, `(F6)` | Complex non-Hermitian $|w^T M w|$ & multi-channel PSD minimax | $M_1=M_2=\mathrm{diag}(1,i)$ vanishes on $E_2^{\boxtimes 2}$ at $(1,0,0,1)$; Sion/cyclic averaging on $C_7$ collapses finite-family PSD minimax to $\ge \vartheta(C_7)$. | **SOUND** |
| `(F4)` | Entropy/purity-penalized primal states on $\mathcal{S}(G)$ | Verified $S(X^*_{C_5}) = 1.070726 > 0$ vs pure $\rho_{I_5}$ ($S=0$), breaking submultiplicativity on $C_5 \to C_5^{\boxtimes 2}$. | **SOUND (verified)** |
| `(F7)` | Hadamard-power primal objectives $(\sum \rho_{uv}^\alpha)^{1/(2-\alpha)}$ ($\alpha\in(1,2)$) | **Exponent polish:** Hölder gives $\le \vartheta(C_5)^{1} \cdot \operatorname{Tr}(\rho^2)^{(\alpha-1)/(2-\alpha)}$ (not $5^{1/4}$); since $\operatorname{Tr}(\rho^2)=1$ requires rank 1 ($\alpha(C_5)=2$), every $\rho\in\mathcal{S}_{\ge 0}(C_5)$ gives strictly $< \sqrt{5}$ (e.g. $X^*_{C_5}$ at $\alpha=1.5$ gives `0.777549`, pure $I_2$ gives `2.0 < sqrt(5)`), violating $I_5$ (`5`). | **SOUND (proof polished)** |

---

## Part II: Audits 1–4 (Theoretical & CPU Numerical Falsification)

### Audit 1: Bounded-$k$ $K^{\otimes k} - J^{\otimes k} \in \mathrm{COP}$ / $\Phi^{(k)}_{\mathrm{COP},\beta}$ — **CLOSED**

1. **Exact Collapse of $\Phi^{(k)}_{\mathrm{COP},0}$ to $\alpha(G^{\boxtimes k})^{1/k}$ (`ub2_quantum_information` Kill-Switch #2 Triggered):**
   - *Theorem:* For every finite graph $G$ and every $k \ge 1$, $\Phi^{(k)}_{\mathrm{COP},0}(G) = \alpha(G^{\boxtimes k})^{1/k}$ identically.
   - *Proof:* Soundness on $w = \mathbf{1}_I$ ($I \in \mathcal{I}(G^{\boxtimes k})$) gives $t \ge \alpha(G^{\boxtimes k})^{1/k}$; Motzkin–Straus with $Z = A_G$ gives $(I + A_G)^{\otimes k} = I + A_{G^{\boxtimes k}}$, so $\alpha(G^{\boxtimes k})(I + A_G)^{\otimes k} - J^{\otimes k} \in \mathrm{COP}_{|V|^k}$ achieves $t = \alpha(G^{\boxtimes k})^{1/k}$.
   - *Exact Numerical Check (`audit_ub2_all.py`):*
     - $C_5$ ($\alpha_1=2, \alpha_2=5, \alpha_3=10$): $\Phi^{(k)}_{\mathrm{COP},0}(C_5) = 2.000000,\ 2.236068,\ \mathbf{2.154435 < \sqrt{5}}$ (**violates `W32.3` and $\Theta(C_5)$ at $k=1, 3$**).
     - $C_7$ ($\alpha_1=3, \alpha_2=10, \alpha_3=33$): $\Phi^{(k)}_{\mathrm{COP},0}(C_7) = 3.000000,\ \mathbf{3.162278},\ \mathbf{3.207534} < 3.258840 \le \Theta(C_7)$.
     - $C_7^c$ ($\alpha_1=2, \alpha_2=4, \alpha_3=8$): $\Phi^{(k)}_{\mathrm{COP},0}(C_7^c) = 2.000000,\ \mathbf{2.000000},\ \mathbf{2.000000} < 2.036699 \le \Theta(C_7^c)$.
   - *Consequence:* Pure bounded-$k$ $M^{\otimes k} - J^{\otimes k} \in \mathrm{COP}$ **only** upper-bounds $\alpha(G^{\boxtimes k})^{1/k}$, **never** $\Theta(G)$, and fails $\boxtimes$-submultiplicativity ($\Phi^{(2)}(C_7^{\boxtimes 170}) \ge 3.25884^{170} \gg \sqrt{10}^{170}$).
2. **Inner Cone $\mathrm{COP}_0 = \mathrm{PSD} + \mathrm{NN}$ Collapses to $\ge \vartheta(G)$ for ALL $k \ge 1$:**
   - *Theorem:* For any $S \in \mathcal{E}(G)$, if $M^{\otimes k} - J^{\otimes k} = P + N$ with $P \succeq 0$ and $N \ge 0$ entrywise, then $Z := M^{\otimes k} - N = P + J^{\otimes k}$ satisfies $Z_{uu} \le t^k$, $Z_{uv} = -N_{uv} \le 0$ on all non-edges of $G^{\boxtimes k}$, and $Z - J^{\otimes k} \succeq 0$—a valid dual certificate for Schrijver's $\vartheta'(G^{\boxtimes k})$. By `c7_pow_schrijverTheta_eq` (`AsymptoticSpectrumProbe.lean`), $t^k \ge \vartheta'(C_7^{\boxtimes k}) = \vartheta(C_7)^k$.
   - *Exact SDP Verification (`k=2`, Clarabel scan over $r \in [-0.4, 2.0]$):* `C5` $\min t = 2.23606798$ ($r=0.70$, $\lambda_{\min}(M_0)=-0.1326$); `C7` $\min t = 3.31766721$ ($r=0.60$, $\lambda_{\min}(M_0)=-0.0812$, and at $r=1.0$ Motzkin–Straus $I+A_{C_7}$ gives $3.31766721$); `C7c` $\min t = 2.10991627$ ($r=0.90$, $\lambda_{\min}(M_0)=-1.0223$).
3. **Why No Bounded-$k \to \infty$ Non-Conic Lifting Lemma Exists:**
   - While $M^{\otimes k} - J^{\otimes k} \in \mathrm{COP}\ \forall k \ge 1$ does not collapse to $\mathrm{PSD}$ (indeed $\inf \{t : \exists S\in\mathcal{E}(G),\ (tI+S)^{\otimes k} - J^{\otimes k} \in \mathrm{COP}\ \forall k \ge 1\} = \Theta(G)$ tautologically via $S = t A_G$), any finite-$k$ condition $M^{\otimes k} - J^{\otimes k} \in \mathrm{COP}$ supplemented by $\mathrm{B}_\beta^{(k)}(G; M) \ge 0$ either (i) enforces an inner $\otimes$-closed matrix cone inside $\mathrm{PSD}+\mathrm{NN}$ or $\mathrm{COP}$ (collapsing to $\ge \vartheta(C_7)$ by `ConicSubmultCollapse.lean` and §2 above), OR (ii) fails to prevent $t < \Theta(C_7)$ at finite $k$ (e.g., $M = t(I+A_{C_7})$ with $t = 3.25$ holds at $k=1..4$ yet fails at $k=5$ via `ref367`), unless $\mathrm{B}_\beta^{(k)}$ *already* solves $\Theta(C_7) \le t$ directly.

### Audit 2: Dual Convex-Corner $\Phi_{\mathrm{OL}}$ / $\Phi_{\mathcal{A}}$ — **UNINSTANTIATED (`[GAP-UB2]` / `[GAP 2]`)**

1. **Scope of Lean 4 Seals:** `ConicSubmultCollapse.lean` + `ConvexCornerAndQuad113Reduction.lean` (`shiftAvg_mem`, `polarCorner_uniform_mul_le`) + `AsymptoticSpectrumProbe.lean` (`vrana_vt_simplex_collapse`) force any $\mathrm{Aut}(C_7)$-invariant convex corner $B(C_7) \subseteq \mathrm{STAB}(C_7)^\circ$ to optimize at uniform $a = \mu \mathbf{1}_7$ ($\mu \in (0.30141661, 0.30685765]$), and kill any $\otimes$-closed conic certificate $(M-J)^{\otimes k} \in \mathrm{COP}$. They do **not** forbid an abstract $\otimes$-closed convex corner $B(G) \subseteq \mathrm{STAB}(G)^\circ$ strictly containing $\mathrm{TH}(\overline{G})$ (which exists iff $\Theta(C_7) < \vartheta(C_7)$ by Strassen–Zuiddam Theorem A).
2. **Falsification of Proposed Instantiations:**
   - **`Phi_OL` (`ub2_variational_physics` §3.2):** $\mathcal{E}_{\mathrm{HC}}(G, \tilde{W}, a) \le 1$ is never explicitly defined. The remaining equation $\tilde{W}_G^{\mathrm{NL}}(x) = x^T \tilde{W}_+ x - x^T \tilde{W}_- x \ge (\sum x_v)^2\ \forall x \ge 0$ is identically $\tilde{W} - J \in \mathrm{COP}$, which admits $t=3$ at $d=1$ (violating `367 > 3^5` at $d=5$ and `5 > 2^2` on $C_5$) and fails `Theorem 1` pullback at $t = 3.28$ ($r=0.567073$: $w_{E_2}^T (Z_{E_2} \otimes (M_{3.28}-J_7)) w_{E_2} = -0.071604 < 0$).
   - **`Phi_A` (`ub2_asymptotic_spectrum` §3.1 Def. 2):** Defining $\mathcal{A}(G)$ by self-power antiblocking ($\forall d \ge 1, \forall I \in \mathcal{I}(G^{\boxtimes d}), \sum_{u \in I} \prod_r a_{u_r} \le 1$) tautologically equals $\Theta(G)^{-1}$ on uniform $\mu \mathbf{1}$ AND **violates $\otimes$-closure**: on $I_7 = \{(v,v)\} \subset C_7 \boxtimes C_7^c$, taking $a = 0.305 \cdot \mathbf{1}_7$ ($\mu^{-1} = 3.2787 < \vartheta(C_7)$) and $b = \vartheta(C_7^c)^{-1} \mathbf{1}_7$ gives $\sum_{(v,v)\in I_7} a_v b_v = 7 \times 0.305 \times 0.473952 = \mathbf{1.011888 > 1}$.
   - *Conclusion:* `[GAP-UB2]` / `[GAP 2]` remains an open existential gap with no computable generator to test in Stage 3.

### Audit 3: Non-Tight CVZ $\Phi_\theta^{(m)}$ ($r \ge 4$ Non-Circulant Tensors) — **PROVED CLOSED**

1. **Blackboard Closure Theorem ($\forall m \ge 2, \forall r \ge 1, \forall \theta \in \Delta_m$):**
   - *Step 1 (Schur–Weyl / CVZ Upper Bound on Asymptotic Slice Rank):* For any $T \in (\mathbb{C}^r)^{\otimes m}$, decomposing $T^{\otimes d}$ across $S_d \times \mathrm{GL}_r(\mathbb{C})^m$-isotypic blocks $(\lambda^{(1)},\dots,\lambda^{(m)}) \vdash_r d$ (at most $(d+1)^{rm}$ blocks) bounds each nonzero block's slice rank by $\min_{j \in [m]} \dim(\mathbb{S}_{\lambda^{(j)}}(\mathbb{C}^r) \otimes [\lambda^{(j)}]) \le (d+1)^{\binom{r}{2}} \min_j e^{d H(\lambda^{(j)}/d)}$. By Kempf–Ness / Brion (CVZ 2018), every nonzero block satisfies $(\lambda^{(1)}/d,\dots,\lambda^{(m)}/d) \in \Delta(T)$. Subadditivity of slice rank yields
     $$\limsup_{d\to\infty} \mathrm{sr}(T^{\otimes d})^{1/d} \le \sup_{P \in \Delta(T)} \exp\!\left(\min_{j \in [m]} H(P_j)\right) \le F_\theta(T) \qquad \forall \theta \in \Delta_m.$$
   - *Step 2 (Clique-Tensor Floor via `HigherOrderPartitionRank.lean` + Bukh–Cox):* Any $T \in \mathrm{Clique}_m^{\mathbb{C}}(G)$ restricts to a clique $m$-tensor $\widetilde{T} \le_{\mathrm{res}} T$ on $G$, so $\widetilde{T}^{\otimes d} \le_{\mathrm{res}} T^{\otimes d}$. By `cliqueTensor_sliceRank_ge_minrank_algClosure` (`HigherOrderPartitionRank.lean`), `fracHaemers_oddCycle` (`StructuralBounds.lean`), and Bukh–Cox fractional Haemers multiplicativity (`arXiv:1802.00476`), $\mathrm{sr}(T^{\otimes d}) \ge \mathrm{sr}(\widetilde{T}^{\otimes d}) \ge \operatorname{minrk}_{\mathbb{C}}(G^{\boxtimes d}) \ge \mathcal{H}_f^{\mathbb{C}}(G)^d$.
   - *Step 3 (`W32.3` & Lovász Kill):* Hence for **every** $m \ge 2$, **every** $r \ge 1$ (tight or non-tight, circulant or non-circulant, Hilbert–Mumford stable or unstable), and **every** $\theta \in \Delta_m$:
     $$\Phi_\theta^{(m)}(C_5) \ge \mathcal{H}_f^{\mathbb{C}}(C_5) = 2.5 > \sqrt{5}, \qquad \Phi_\theta^{(m)}(C_7) \ge \mathcal{H}_f^{\mathbb{C}}(C_7) = 3.5 > \vartheta(C_7).$$
2. **Numerical Verification (`audit_ub2_all.py`, `audit_ub2_adversarial_cvz.py`):**
   - Calibrated Gurvits + L-BFGS solver on $W$ (`1.889882`, exact `1.889882`) and $3\times 3\times 3$ tight $i+j+k=2$ (`2.755105`, exact `2.755105`). *(Note: `stage6` cited `2.749459` for `CW1`; for unweighted $e_{002}+e_{020}+e_{200}+e_{011}+e_{101}+e_{110}$ exact $F_{(1/3)} = 2.755105$.)*
   - Explicit non-circulant, non-tight clique 3-tensors:
     - $C_5$ $5\times 5\times 5$ (10 trials incl. asymmetric upper-triangular/W-like/complex + skewed $\theta$): $\min F_\theta = \mathbf{4.994817}$; Powell direct minimization: $\mathbf{4.999357}$; nuclear-min SDP: `5.000000`.
     - $C_5$ exact $r=4$ (`diag+12` and general L-BFGS fits, err $\le 1.7\times 10^{-5}$): $F_{(1/3)}(T_4) = \mathbf{3.999829..4.000000}$, $F_{(1/3)}(\widetilde{T}) = \mathbf{4.999811..5.000000}$.
     - $C_5$ exact $r=3$ (`fit_err = 4.58e-11`): $F_{(1/3)}(T_3) = \mathbf{3.000000 > 2.5 > \sqrt{5}}$.
     - $C_7$ $7\times 7\times 7$ (6 trials + nuclear-min SDP): $\min F_\theta = \mathbf{6.994995}$ (all $\ge 3.5 > \vartheta(C_7)$).
   - **Verdict:** Kill-Switches K1 and K2 of `ub2_nonlinear_complexity` trigger unambiguously; $\Phi_\theta^{(m)}$ is closed.

### Audit 4: `9/4` Price Extension (`thm:extension`) + Fano Associator + Multi-Copy Minimax — **CLOSED**

1. **Direct Source Audit of `prices.tex` (`thm:extension`):**
   - `thm:extension` (`The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/prices.tex` L69–185) is a Hahn–Banach supporting-hyperplane criterion for extending an *existing* valued price $p$ from base tensor sites $S$ to $S \sqcup L$ via the assisted cost $\beta_p(T) = \sup_{m\ge 1}\frac{1}{m}\sup_\ell p(\ell(T^{\otimes m}))$.
   - Over $(\mathcal{G}, \sqcup, \boxtimes)$ without tensors, `thm:extension` reduces tautologically to Zuiddam's existence theorem $\min_{\Phi \in \Delta(\mathcal{G})} \Phi(C_7) = \Theta(C_7)$ unless supplied with an *existing* partial price already separating $C_7$ from $\vartheta(C_7)$.
   - Over clique $m$-tensors, any spectral point extending $F_\theta$ collapses by Audit 3 ($\ge 3.5$ on $C_7$, $\ge 2.5$ on $C_5$); non-Euclidean tripod geometries in `9/4` lower-bound $\omega$ rather than upper-bounding $\Delta(q)$.
2. **Fano & $C_7^c$ Associator 3-Tensors (`audit_ub2_all.py`):**
   - $G_2$ Fano 3-form $\varphi_{ijk}$: $F_{(1/3)} = \mathbf{7.000000}$ (Kempf–Ness semistable).
   - $C_7^c$ triangle-associator 3-tensor: $F_{(1/3)} = \mathbf{7.000000} > \sqrt{5}$ (fails `W32.3`).
3. **Non-Linear Multi-Copy Minimax:** Finite-family PSD minimax collapses to $\ge \vartheta(C_7)$ (`K7`/`F6`), bounded-$k$ copositive minimax collapses (`Audit 1`), and convex-corner minimax lacks any explicit generator (`Audit 2`). No viable `UB-2` invariant emerges.

---

## Part III: Honest Status of Door `UB-2` & Stage 3 Redirect Specification

### 3.1 Final Status of `UB-2`

| Candidate | `W32.3` Check | $\boxtimes$-Submult Check | $\Phi(C_7) < \vartheta(C_7)$? | Final Stage 2 Disposition |
|---|---|---|---|---|
| 32 Stage 1 No-Go Classes (`2.1–2.7`, `Traps 1–10`, `K1–K8`, `F1–F7`) | Fails / Collapses | Fails / Collapses | No ($\ge \vartheta$ or $\ge 3.5$) | **PRUNED (Permanent Blackboard Seal)** |
| $\Phi^{(k)}_{\mathrm{COP},\beta}$ (Audit 1) | Fails $k=3$ ($2.1544<\sqrt{5}$) | Fails ($=\alpha_k^{1/k}$); `COP_0` $\to \vartheta$ | Unsound ($\alpha_k^{1/k}$) or $\vartheta$ | **PRUNED (Kill-Switch #2 Triggered)** |
| $\Phi_{\mathrm{OL}}$ / $\Phi_{\mathcal{A}}$ (Audit 2) | Conditional on `[GAP-UB2]` | Conditional (`Phi_A` Def.2 fails `1.0119>1`) | Uninstantiated | **PARKED (Open Existential Problem; Zero Stage 3 Compute)** |
| Non-tight CVZ $\Phi_\theta^{(m)}$ (Audit 3) | **FAILS** ($\ge 2.5 > \sqrt{5}$ on $C_5$) | Holds | **NO** ($\ge 3.5 > \vartheta(C_7)$) | **PRUNED (Schur–Weyl + Bukh–Cox Proof)** |
| `9/4` `thm:extension` + Fano + Minimax (Audit 4) | Fano/$C_7^c$ $= 7.0 > \sqrt{5}$ | Tautological on $\mathcal{G}$ | No | **PRUNED / CIRCULAR** |

### 3.2 Recommended Stage 3 Redirect (Zero `UB-2` Compute; Pivot to `UB-1`)

Do **not** launch Stage 3 compute on any `UB-2` proxy above. Instead, redirect `UB-2` analytical capacity directly to **Door `UB-1`** (fixed-target $\mathbb{Z}_7^d$ hard-core + multi-axis odd-7-cycle frustration, which does **not** require universal $\boxtimes$-submultiplicativity on arbitrary $G \boxtimes H$):
1. **Import 1 (`Signed-tensor-densities`):** Apply 2D coordinate-rectangle sweeps ($d = s \times m$) + Möbius $k$-tuple encounter centering + marked-cell stabilizer entropy directly to hard-core $\mathbf{1}_I \in \{0,1\}^{\mathbb{Z}_7^d}$.
2. **Import 2 (`Exponential-PSD-rank`):** Couple $\{0,1\}$-integrality with $\Omega(d)$-block mod-2 odd-7-cycle holonomy so $L=2,4,6$ even bounces (`10.50` 2-slice/2-arc collapse) are excluded.
