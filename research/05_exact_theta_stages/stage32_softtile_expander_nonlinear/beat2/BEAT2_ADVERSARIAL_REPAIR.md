# Stage 32 Phase 1 Beat 2A: Cross-Family Adversarial Audit & Constructive Repair

- **Author:** `adversarial-repair` (Claude Opus 5.5 High), Chair 4
- **Date:** 2026-12-12 | **Launch:** `#556` | **Audited:** `#553` ([BEAT1_T32_1_SOFTTILE_LPTILE.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_1_SOFTTILE_LPTILE.md)), `#555` ([BEAT1_T32_2_PRODUCT_EXPANDER.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_2_PRODUCT_EXPANDER.md)), `#554` ([BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md))
- **Corridor (UNCHANGED):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672074$. The audited $d=700$ lower checkpoint is $3.2588407547461085$.
- **Constants:** $u_1 = 0.5549581321$, $\bar\vartheta := \vartheta(\overline{C_7}) = 1+2u_1 = 2.1099162642$, $F_0 = \vartheta_7^2/7 = 7/\bar\vartheta^2 = 1.5724165$.
- **Tags:** `[PROVED]`, `[CERTIFIED NUMERIC — FP]`, `[HEURISTIC]`, `[CONDITIONAL]`, `[OPEN]`. Local-search values are never reported as bounds.
- **Compute:** one tiny CPU-only exact Lovász LP probe (§1.3), using cutting planes plus a full-group FFT certificate. Afterwards `scratch/` was emptied.

---

## 0. Verdict Table

| Claim | Verdict | One-line reason |
|---|---|---|
| `Thm 32-2.1` (joint-$Q$ tensor-Lovász kernel) | **PASS (proof) / DOMINATED (content)** | Every line checks, including $t\ge2$ Cauchy–Schwarz on every character. But a 2-line **Diagonal-Embedding Lemma R32-1** gives $\delta\le\bar\vartheta^{-n_0}$ for all $m$: on `Cyc4` that is 697× stronger than $0.3988$, with $K=0.5357$ instead of $4.35$. The "Phase-2 target $K\le1.3393$" is already beaten. |
| Open Problem `32-2-B` (coupled MDS) | **ANSWERED (toy, FP)** | Exact Lovász on a coupled $[m,2]_7$ RS extension decays beyond one block only at small $m$, and the surplus fades as $m$ grows: $\bar\vartheta_H = 8.169 \to 6.272 \to 5.508 \to 5.330$ for $m=4..7$, against the floor $\bar\vartheta^{n_0}=4.452$. It **never** reaches $\bar\vartheta^{2n_0}=19.82$. |
| `Thm 32-2.2` (super-code rigidity) | **PASS WITH REPAIR** | At $s=1$, $\ker(\pi_{S_1}\vert_W)$ can have dimension 1 (the coset shift $\lambda(q)\ne0$). Repaired bound: $r\le 2+\tfrac76 d_0 w_0(1)$. For $s\ge2$ the proof is sketch-level with constants not optimized. |
| `Thm 32-2.3` (Bose–Burton peeling) | **PASS / DOMINATED** | A first-moment random subspace (**Lemma R32-2**) gives **total** edge mass $\sum_{q\in W\setminus0}S_1(q)\le e^{-c\gamma n}$ at the same codimension. Fusing it with `Thm S31-2A.2` kills the bad-edge penalty (§1.5). |
| `Prop 32-2.A/B`, `32-2.4` | PASS | Correct. 32-2.A is elementary. |
| `Prop 32-2.5` | PASS / RELABEL | PSD holds by construction ($\Psi$ is a Lovász kernel). The real content is a transportation-feasibility statement. |
| `Thm B1-32.1` (Galois non-flatness) | **PASS / ZERO ASYMPTOTIC LEVERAGE** | The norm argument quantifies non-flatness only as $\gtrsim 11.6^{-(2d+k)}$, so it can never feed an exponential void. |
| `Thm B1-32.2` (homogeneous minimax) | **PASS + SHARPENED** | New two-sided bound $1+\tau_M\,\mathrm{hom}\le \mathrm{LP_{tile}}\le 1+\mathrm{hom}$, with $\tau_M = 1-\max_{x\ne0}T(x)$ (answers Q2). New exact min-entropy identity (Prop R32-3). |
| `Thm B1-32.3` (`QP_L2`) | PASS | It is the Rényi-2 relaxation of the exact Rényi-$\infty$ identity, which explains the 27–430× loss. |
| `k=1` "log-void explosion" | **RE-DIAGNOSED** | It is mostly **hole collapse** $\vert Z\vert:1110\to2$. The trivial bound $\mathrm{LP}\le1+\vert Z_k\vert$ alone gives 34.2% lifted void on `IrredShear_d5`. The exact recursion is $Z_k=Z_{k-1}\cap(Z_{k-1}\pm u_k)$ (3-AP count). |
| `Thm 32-3.1(1),(2),(4),(5)` | PASS | (1) is the Delsarte–Lovász bound in convolution form. (2) is exact but only qualitative. |
| `Thm 32-3.1(3)` (mod-7 deconvolution) | **PASS / VACUOUS AS A CONSTRAINT** | It is an invertible reparametrization $C\leftrightarrow S$, valid on **every odd** cycle (not exclusive to $C_7$). The Lovász tensor ghost satisfies (C1) and the (C2) cube bound with large margin. |
| `Open Lemma 32-3A-Main` | **REFORMULATE** | All content sits in binary idempotence, which is the original problem. Repair: a translation-invariant 3-point (Lasserre-2) triple-correlation formulation linked to the $B_3$-$\mathcal K_1$ SDP. The low-doubling GGMT branch has a constant gap. |
| `Thm 32-3.2(1)` (raw-bag collapse) | **PASS** | Genuine and correct diagnosis. |
| `Thm 32-3.2(2)` (Section-Gram forcing) | **CONDITIONAL** | Needs $\vert C\vert\ge(1-\varepsilon)\vartheta^n$, not $\vartheta^ne^{-o(n)}$. Repair R32-4 is an exact, amortizable **Motzkin–Straus Section-Gram law**: $1+2\overline{\deg}_2+2\overline{\deg}_3\ \ge\ \vert C\vert/\alpha(H)$. |
| `Thm 32-3.2(3)` (Birkhoff–Sinkhorn) | PASS | Astra6.2 is stated for $\max_K$ over the convex hull, so product kernels are legal. |
| `I_108` "rigid jamming 31<33" | **HEURISTIC** | Only greedy maximal extension was run. An exact MIS-extension check is needed. Also $\Gamma=0.2505<0.3647$ even on this instance. |

---

## 1. Track 32-2 (`infdim-geometer`): Joint-$Q$ Kernel, Rigidity, Peeling

### 1.1 Line-by-line audit of `Thm 32-2.1`: the proof is correct

Setup: $H_m=H_0^{\oplus m}\oplus\{(\sigma_1u,\dots,\sigma_mu):u\in Q'\}$. As an abstract group this is $H_0^m\times Q'$, so the characters are exactly $\eta(u)\prod\xi_i(h_i)$ ✓.

- **Support.** $E_{H_m}=\{(h;u):u\ne0,\ h_i\in E(\sigma_iu)\ \forall i\}$, because $u=0$ forces $h_i\in H_0\cap B_1^{n_0}=\{0\}$. The kernel $\phi$ is supported on $\{0\}\cup E_{H_m}$ ✓. For an independent $C$, the identity $\sum_{c,c'}\phi(c-c')=\phi(0)\vert C\vert$ needs exactly $\operatorname{supp}\phi\subseteq\{0\}\cup E$ ✓.
- **$t=0$:** $\hat\phi(0;\eta)=C_{\rm shift}+\sum_{u\in Q'}\overline{\eta(u)}\hat f_u(0)$, using $f_0=\delta_0$. This equals $C_{\rm shift}$ plus the restriction to the subgroup $H_0\oplus Q'$ of the PSD function $\phi_{\rm Lov}$, so it is $\ge C_{\rm shift}$ ✓.
- **$t=1$:** all the other factors $\hat\mu(0)=1$. For $\sigma_i=-1$ use $\hat f_{-u}(\xi)=\hat f_u(-\xi)$. The term is the same restricted-Lovász transform at $(\sigma_i\xi_i,\eta)$ ✓.
- **$t\ge2$:** $\vert\hat\mu\vert\le1$ on every untouched block. Cauchy–Schwarz on two touched blocks then gives $\le M_2(H_0;Q')$, with $\vert\hat\mu_{-u}\vert=\vert\hat\mu_u\vert$ ✓.
- **Tensorization** over *block-factored* $H=\bigoplus_\ell H^{(\ell)}$: here $E_H\cup\{0\}=\prod_\ell(E_\ell\cup\{0\})$ and $\widehat{\otimes\phi^{(\ell)}}=\prod\hat\phi^{(\ell)}\ge0$ ✓.

**Scope note.** The sentence "$H'=H_0^{\oplus m}$ proves Conjecture D, D', `Thm S31-2A.1` simultaneously" holds **only for the class of signed-diagonal block-factored extensions**. It must not be read as a general statement.

### 1.2 Catch: `Thm 32-2.1` is strictly dominated by a 2-line embedding lemma

**Lemma R32-1 (Diagonal-Embedding Lemma) `[PROVED]`.**
- *Statement.* Let $D:=\{(\sigma_1x,\dots,\sigma_mx): x\in H_0\oplus Q'\}\le H_m$. Then $G_{H_m}[D]\cong C_7^{\boxtimes n_0}[H_0\oplus Q']$, and for **every** $m\ge1$
  $$\frac{\vartheta(G_{H_m})}{\vert H_m\vert}\ \le\ \frac{1}{\sum_{u\in Q'}S_1(u)}\qquad\Big(=\bar\vartheta^{-n_0}\ \text{when } Q'=Q_0\Big).$$
- *Proof, part 1 (the embedding).* Write $x=u+h$ with $u\in Q'$ and $h\in H_0$. Then $(\sigma_ix)_i=(\sigma_iu+\sigma_ih)_i\in H_m$.
- *Proof, part 2 (the induced graph).* A difference $(\sigma_ix)_i$ is an edge iff every $\sigma_ix\in B_1^{n_0}\setminus\{0\}$, i.e. iff $x\in B_1^{n_0}\setminus\{0\}$.
- *Proof, part 3 (the kernel).* Extend the restricted Lovász kernel of $D$ by zero to $H_m$. Extension by zero from a subgroup preserves positive-definiteness, because its transform is a fibre-average of the original. The extended kernel is supported in $\{0\}\cup E_{H_m}$. $\square$

This is the kernel of `Thm 32-2.1` with **$C_{\rm shift}=0$**. The $t\ge2$ problem disappears because the kernel lives on the diagonal, where every block sees the same character.

| Base | `Thm 32-2.1` $\delta_*$ | **Lemma R32-1** $\bar\vartheta^{-n_0}$ | Gain | `Thm 32-2.1` $K$ | **R32-1** $K=\frac{d_0}{n_0\ln\bar\vartheta}$ |
|---|---:|---:|---:|---:|---:|
| `EF53` (5,3) | 0.402664 | 0.023915 | 16.8× | 2.1986 | **0.5357** |
| `CyclicIrred_d3` (7,4) | 0.406965 | 0.005372 | 75.8× | 3.3369 | **0.5739** |
| `Cyc4` (10,6) | 0.398767 | 0.000572 | 697× | 4.3508 | **0.5357** |

R32-1 *is* the "single-block Lovász projection ceiling" of `#551 Prop P0-2.1`. So `Thm 32-2.1` is not a new repair of `Cor 31-3.7A`; the repair already existed in Phase 0.

Two sanity remarks:
- **Universal bounds.** Since $M_2\le\sum_{u\ne0}S_1=\bar\vartheta^{n_0}-1$, we always have $\delta_*\le\tfrac12$. Any Cayley graph with one edge $e$ has $\delta\le3/7=0.4286$, because the coset orbit of $\langle e\rangle$ induces a supergraph of $C_7$. So $\delta_*\approx0.40$ is barely below the trivial $3/7$.
- **Twisted generalization of R32-1.** Replace $\sigma_i$ by signed-permutation automorphisms $P_i$ of $H_0$ (for example cyclic shifts of `Cyc4`). The embedding $\{(P_ix)_i\}$ still induces $C_7^{\boxtimes n_0}$. Block-factored products multiply. `[PROVED]`

### 1.3 What breaks for coupled / MDS extensions (Open Problem `32-2-B`), with a direct answer

**(a) Where the kernel breaks `[PROVED]`.** Exactness at $t=1$ needs the coset weight $S(q)$ to equal the Lovász mass $S_1(q_i)$ of the coset in *every* block at once. For $q=(A_iw)_i$ with non-synchronized $A_i$, no $S$ can do this. If $S$ depends only on $A_iw$, block $i$ is fine and block $j\neq i$ is not; constant $S$ fails at $t=1$.

**(b) Strong-product embeddings saturate at one block `[PROVED]`.** Take $Q=G\otimes Q_0$ with $G\in\mathbb F_7^{m\times s}$. Then $D_G=\{(\sum_jg_{ij}z_j)_i\}\le H$ and $G_H[D_G]\cong\Gamma_G^{\boxtimes n_0}$, where $\Gamma_G=C_7^{\boxtimes m}[\mathrm{col}(G)]$, because coordinates decouple.

For an MDS $G$ with rows $(1,a_i)$, $s=2$, $m\ge4$:
- If $z_2\ne0$, the $m$ values $z_1+a_iz_2$ are distinct and cannot all lie in $\{0,\pm1\}$.
- Hence $\Gamma_G$ is 7 disjoint copies of $C_7$, and the embedding certifies only $\bar\vartheta^{-n_0}$, the same as $s=1$.
- More generally, any synchronized embedding of $C_7^{\boxtimes N}$ needs $N$ disjoint-support $B_1$ representatives inside each block. So $N\le n_0$ **independently of $s$**.

**(c) Exact Lovász on a toy coupled MDS extension `[CERTIFIED NUMERIC — FP]`.**
- *Setup.* $H_0=\langle(1,3)\rangle\le\mathbb F_7^2$. It is edge-free, has `empty_Q = 0`, $d_0=1$ and $\bar\vartheta^{n_0}=4.451747$. Take $Q=\mathrm{RS}[m,s]_7$ and $H=\{y:(\pi(y_i))_i\in Q\}$.
- *Method.* Compute $\bar\vartheta_H:=\max\{\sum\phi:\phi(0)=1,\ \operatorname{supp}\phi\subseteq\{0\}\cup E_H,\ \hat\phi\ge0\}$, which gives $\vartheta(G_H)/\vert H\vert=1/\bar\vartheta_H$. Cutting planes were used; the final certificate is a full $\vert H\vert$-point FFT with $\min\hat\phi\ge-7\cdot10^{-14}$.

| $(m,s)$ | $\vert H\vert$ | $\vert E_H\vert$ | $\bar\vartheta_H$ | density bound | one-block floor $\bar\vartheta^{n_0}$ | full decay $\bar\vartheta^{sn_0}$ |
|---|---:|---:|---:|---:|---:|---:|
| (4,1) diagonal | $7^5$ | 36 | **4.451747** | 0.224631 | 4.451747 | 4.451747 |
| (5,1) diagonal | $7^6$ | 68 | **4.451747** | 0.224631 | 4.451747 | 4.451747 |
| (4,2) | $7^6$ | 138 | **8.169440** | 0.122407 | 4.451747 | 19.818 |
| (5,2) | $7^7$ | 190 | **6.272144** | 0.159435 | 4.451747 | 19.818 |
| (6,2) | $7^8$ | 276 | **5.508262** | 0.181545 | 4.451747 | 19.818 |
| (7,2) | $7^9$ | 428 | **5.329731** | 0.187627 | 4.451747 | 19.818 |
| (4,3) | $7^7$ | 938 | **56.10786** | 0.017823 | 4.451747 | 88.23 |

**Answer to the `32-2-B` question.**
- For diagonal extensions, Lovász equals the embedding bound exactly, as R32-1 predicts.
- For coupled $[m,2]$ RS extensions, Lovász theta does **not** decay like $\bar\vartheta^{-2n_0}$. Its surplus over one block shrinks monotonically with $m$ ($8.17\to6.27\to5.51\to5.33$ for $m=4..7$) towards the floor $4.452$. The floor is forced because RS codes contain the constants, so $H\supseteq$ diagonal.

So in the coupled sub-Lovász band, "$r\le K\gamma n$ with $H'=H_0^{\oplus m}$ forced" **cannot be proved by any Lovász-type argument at large $m$**. Either it needs non-Lovász input (Schrijver / 3-point / entropic), or it is false.

**Constructive repair.** Keep **Conjecture D'** with a *free* $H'$; this is how `#555`'s own Obstruction 32-2.B(2) already reads it. Re-target `Thm 32-2.1`'s $\mu$-normalized machinery at coupled $Q$, which is where it is not dominated. The toy values $(8.17, 6.27, 5.51, 5.33;\ 56.1)$ are now exact calibration targets for any coupled kernel ansatz.

**Next probe (cheap).** Compute exact or ILP $\alpha(G_H)$ on the $(4,2)$ and $(5,2)$ toys. If $\alpha$ density stays near the Lovász value, as $m$ grows, rather than near the info-set projection value $\alpha(C_7^{\boxtimes4})/7^4=108/2401=0.045$, then coupled extensions are genuine adversaries to any "decay in $r$" statement.

### 1.4 `Thm 32-2.2`: PASS WITH REPAIR

The $s'=1$ step claims that $\pi_{S_1}\vert_W$ is injective. Write $H_{\rm big}=\{(h;q):q\in W,\ L(h)=\lambda(q)\}$.
- For $q\in\ker\pi_{S_1}\vert_W$ we get $L(E(q))=\{0\}$. Such a $q$ is **edge-free precisely when $\lambda(q)\ne0$**; no contradiction arises.
- What edge-freeness does force is $\ker(\pi_{S_1}\vert_W)\cap\ker\lambda=0$, so $\dim\ker\le1$.
- **Repaired:** $r\le r'+1\le\dim V+2\le 2+\tfrac76d_0w_0(1)$.

For $s'\ge2$:
- The pigeonhole-and-information-set count and the induction (on $W_0$ the $\alpha^*$-component of the constraint is frozen, giving codimension $\le1$ and a reduction to $s'-1$) check out.
- Recurrence: $f(s')\le1+f(s'-1)+O(d_0s'/\ln(1/\rho))$, so $f=O(d_0s'^2/\ln(1/\rho))$ ✓.
- Tag: `[PROVED, sketch-level constants]`.

### 1.5 `Thm 32-2.3`: PASS, and a strictly stronger, simpler replacement

**Lemma R32-2 (first-moment total-mass peeling) `[PROVED]`.**
- *Statement.* Let $W$ be a uniformly random subspace of $Q$ of codimension $k$. Then
  $$\mathbb E_W\sum_{q\in W\setminus0}S_1(q)=\sum_{q\ne0}S_1(q)\Pr[q\in W]\le e^{\gamma n}7^{-k}.$$
  So with $k=\lceil(1+c)\gamma n/\ln7\rceil$ there is a $W$ whose **total** Lovász edge mass in $H'=H_0\oplus W$ is $\le e^{-c\gamma n}$.
- *Consequence.* This implies `Thm 32-2.3`'s per-coset statement at the same codimension, without the $+\ln3$, and needs neither Bose–Burton nor the $\pm q$ pairing.

**Fusion with `Thm S31-2A.2` (bad-edge 3-block normal form) `[PROVED, modulo the S31-2A.2 penalty definition]`.**
- The penalty is $P=\sum_{z'\in B_1^{m_3'-k}\setminus0,\ N'^\top z'\in S_{M,U_k}}u_1^{\mathrm{wt}(z')}$.
- Each such $z'$ completes to a *distinct* edge $x$ of $H'$, with the extra weight carried by $\le 2d'+k$ coordinates. So $u_1^{\mathrm{wt}(x)}\ge u_1^{2d'+k}u_1^{\mathrm{wt}(z')}$, and
  $$P\ \le\ u_1^{-(2d'+k)}\sum_{q\in W\setminus0}S_1(q)\ \le\ u_1^{-(2d'+k)}e^{-c\gamma n}.$$
- Choose $c\gamma n\ge(2d'+k)\ln(1/u_1)+\ln(1/\epsilon)$. This costs extra codimension $0.3032(2d'+k)$ and makes the S31-2A.2 factor $(1+P)\le1+\epsilon$.
- Net effect: Conjecture D' extraction becomes a **clean front-end**. Peel at codimension $(1+c)\gamma n/\ln7$, then run the edge-free `LP_tile` / `Blade` machinery with $(1+o(1))$ loss.
- This also resolves `#555`'s interior-$\theta$ warning: the penalty is removed *before* `Blade` acts.

### 1.6 Other items

- `Prop 32-2.4` (dual-distance pinning) is correct, including the $a\ne\pm b$ multiplicity count with 0 of multiplicity 1.
- `Prop 32-2.5`: $\Psi=C\cdot u_1^{\rm wt}\mathbf 1_{B_1}$ in information-set coordinates is PSD *by definition*, so the FFT check is redundant. The theorem is a bipartite transportation feasibility result. Relabel it `[CERTIFIED NUMERIC — LP feasibility]`.

---

## 2. Track 32-1 (`exact-value-theorist`): `LP_tile`, Galois Non-Flatness, `Blade`

### 2.1 `Thm B1-32.1`: PASS, but zero asymptotic leverage

The Parseval identity is correct: every $\hat f(\xi)$ on $\mathcal A_2$ is positive, which gives the strict inequality. The Galois step is also correct:
- $\bar\vartheta=1+2u_1$ is an algebraic integer with conjugates $5.493959$ and $-0.603875$, and norm $-7$.

Quantitatively, the norm bound gives only
$$\vert\bar\vartheta^a-7^b\vert\ \ge\ \frac{1}{\vert5.494^a-7^b\vert\cdot\vert(-0.604)^a-7^b\vert}\ \approx\ 11.59^{-a}\cdot(\text{scale}),$$
where $a = 2d+k$. So Galois non-flatness can only certify an **exponentially small** relative void. It can never supply the $1-e^{-cd}$ void that `Open Lemma S31-2C-Main` needs. Use it as a qualitative separator only.

### 2.2 `Thm B1-32.2`: PASS, plus a two-sided sharpening (answers Q2)

The minimax step needs $T$ even, and it is ($f_0$ is symmetric) ✓.

**Prop R32-5 (two-sided homogeneous equivalence) `[PROVED]`.**
- *Statement.* Let $\tau_M:=1-\max_{x\ne0}T(x)\in(0,1]$. Then
  $$1+\tau_M\,\mathrm{LP^{hom}_{tile}}\ \le\ \mathrm{LP_{tile}}\ \le\ 1+\mathrm{LP^{hom}_{tile}}.$$
- *Proof.* Take $g_Z$ hom-feasible. At $x\ne0$: $T*(\tau_Mg_Z)\le\tau_M\le1-T(x)$. At $x=0$: $(T*g_Z)(0)=\sum_zT(-z)g_Z(z)=0$, since $T$ vanishes on $Z=-Z$. So $\delta_0+\tau_Mg_Z$ is tile-feasible. $\square$

So an exponential gap between `LP_tile` and $1+$`hom` requires $\max_{x\ne0}T(x)\to1$ exponentially. Here $T(x)$ is the coset Lovász mass $S_1(x)<1$ (Galois), observed at $\approx0.93$–$0.97$ for $d\le5$.

`raw − hom = 1.0000` at `k=1` means the optimal $g_Z$ avoids every high-$T$ point (isolated holes).

### 2.3 Exact min-entropy identity: what physical property gives exponential void

**Prop R32-3 (Rényi-$\infty$ identity) `[PROVED]`.**
- *Definitions.* Let $\mathrm{vol}=\sum T=7^d/\mathrm{cap}$ with $\mathrm{cap}=F_0^d/\bar\vartheta^k$. For $q\in\Delta(Z)$ let $P_q:=T*q/\mathrm{vol}$, a probability on $\mathbb F_7^d$.
- *Identity.* Since $\Vert T*q\Vert_\infty=\mathrm{vol}\cdot e^{-H_\infty(P_q)}$,
  $$\mathrm{LP^{hom}_{tile}}=\mathrm{cap}\cdot\max_{q\in\Delta(Z)}\frac{e^{H_\infty(P_q)}}{7^d}.$$
- *Consequence.* The hom-void is exponential **iff every hole distribution $q$ has a soft-tile smear with linear min-entropy deficit** $d\ln7-H_\infty(P_q)\ge cd$.
- `QP_L2` (`Thm B1-32.3`) is exactly the same expression with $H_2\ge H_\infty$. That is why it loses 27–430× of the void: the smears are nearly flat in Rényi-2 but spiky in Rényi-$\infty$.

### 2.4 Re-diagnosis of the `k=1` "log-void explosion": hole collapse, not LP power

**Hole-count bound `[PROVED]`.** Pointwise flatness gives $g(z)\le1$, so $\mathrm{LP_{tile}}(M;U_k)\le1+\vert Z_k\vert$.
- `IrredShear_d5`, $k=1$: $\vert Z\vert=2$, so the lifted value is $\le2.1099\times3=6.33<9.6125=F_0^5$. That is **34.2% void with zero LP**. The LP's extra (raw 2.302) adds the rest.
- *Caveat (from `#557` Catch 1A):* this $\vert Z\vert=2$ hole is the *best* $k=1$ choice. On the exhaustive worst hole $u=[1,1,1,5,0]$, $\vert Z\vert=20$ and the trivial bound gives $2.11\times21=44.3>F_0^5$. There the LP itself is needed (20.42% void). So hole collapse explains the best-case explosion; the worst case still needs the fractional overlap structure.

**Exact `Blade` hole recursion `[PROVED]`.**
- *Recursion.* $\operatorname{supp}T_k=S_{k-1}+\{0,\pm u_k\}$ gives
  $$Z_k=Z_{k-1}\cap(Z_{k-1}+u_k)\cap(Z_{k-1}-u_k),\qquad \vert Z_k\vert=\#\{\text{3-APs in }Z_{k-1}\text{ with common difference }u_k\}.$$
- *Pseudorandom heuristic.* For pseudorandom holes, density $\zeta\mapsto\approx\zeta^3$, a doubly-exponential collapse. That matches $1110\to2$, $650\to6$ and $222\to30$.
- *Structured case.* `M5_ut` ($2840\to1960$) is structured, which is why $|L|=7$ lines survive at $k=0$.

**Asymptotic floor `[PROVED]`.**
- Edge-freeness of the full code $[I\mid M^\top\mid N^\top]$ means $N y\notin S_M$ for every $y\in B_1^{m_3}\setminus0$. So after peeling $k$ columns, the ternary zonotope $N'B_1^{m_3-k}\setminus\{0\}$ of the remaining columns lies in $Z_k$. Holes never vanish before $k=m_3$.
- The whole `Blade` chain then reads
  $$m_3\ \le\ \min_k\big[k+\log_{\bar\vartheta}\mathrm{LP_{tile}}(M;U_k)\big]\ \le\ \min_k\big[k+\log_{\bar\vartheta}(1+\vert Z_k\vert)\big].$$
- $\Theta_{\rm lin}<\vartheta$ needs $m_3\le(\rho_*-c)d$ uniformly, with $\rho_*=\ln F_0/\ln\bar\vartheta=0.60609$.

**Answer to Q1 (is `k=0` ever enough?).** There is an explicit primal witness, `[PROVED]`:
- $g=\delta_0+\lambda\mathbf 1_Z$ with $\lambda=\min_x\frac{1-T(x)}{(T*\mathbf 1_Z)(x)}$ gives $\mathrm{void}\le1-(1+\lambda\vert Z\vert)/\mathrm{cap}$.
- When $T*\mathbf 1_Z$ concentrates around its mean, which is the pseudorandom-holes heuristic, this void is $o(1)$. `[HEURISTIC]`
- When holes are structured (subgroups), `LP_tile` $\ge\vert L\vert$ grows instead.

So **`k=0` Form B is asymptotically dead in both regimes. Proportional `Blade` $k=\theta m_3$ is mandatory.** The all-$d$ target is a statement about the **hole recursion along the code's own columns**, not about $T*q$ for generic $q$.

**Answer to Q3 (why $w=(T*\mathbf 1_Z)^p$ works; adversarial $q$).**
- Any $\nu$ gives a *valid* bound $1+(1-\mathbb E_\nu T)/\min_{z\in Z}(T*\nu)(z)$. The adversary over $q$ is already absorbed by LP duality, so validity is never at risk.
- Efficacy is limited by **isolated holes**, because $\min_z$ is attained where $Z$ has few tile-neighbours, and large $p$ starves those holes.
- Repair: use the **equalizer** $\nu^*$ with $(T*\nu^*)\vert_Z\equiv$ const, which is the complementary-slackness structure of the LP optimum. Get it by multiplicative Sinkhorn steps $\nu\leftarrow\nu\cdot\big(\mathbf 1_{\rm supp}/(T*\nu)\big)$ restricted to the shell.
- This is a cheap analytic family to test in Phase 2.

### 2.5 Proposed all-$d$ physical-space target (Track 32-1)

**Target R32-1A `[OPEN]`.** For irreducible $M$ (dual distance $\ge3$, $\max\vert L\vert$ small), every ternary zonotope $N\cdot B_1^{m}\subseteq Z_0(M)\cup\{0\}$ that comes from an edge-free extension has $m\le(\rho_*-c)d$.

Equivalently: along *any* admissible column sequence, the 3-AP hole recursion satisfies $\log_{\bar\vartheta}(1+\vert Z_k\vert)\le(\rho_*-c)d-k$ for some $k$. Here $Z_0$ is the complement of the 2-fold sumset $S_M=B_1^d+M^\top B_1^d$.

Cross-pollination: this is a "ternary Hilbert cube avoiding a sumset" problem. Slice-rank / polynomial-method bounds (Ellenberg–Gijswijt–Tao) control 3-term configurations in $\mathbb F_7^d$ exponentially, and they are the natural all-$d$ engine for the recursion. `LP_tile` is its fractional shadow. Phase-2 data to gather: $\vert Z_k\vert$ along every admissible $N$ for $d=4..6$, and the $H_\infty$-deficit of the equalizer smear.

---

## 3. Track 32-3 (`harmonic-physicist`): Autocorrelation Soft-Tile & Routing Energy

### 3.1 `Thm 32-3.1`

- **(1) PASS.** The catch that raw $(T_n*\mathbf 1_C)\le1$ fails for nonlinear $C$ is correct. The autocorrelation form *is* the Delsarte–Lovász bound, and the void identity is exactly the Lovász slack.
- **(2) PASS.** Exact. Apply $\sigma:u_1\mapsto u_2=2.24698$ to $\vert C\vert-M_C(x)=\sum_jA_ju_1^j$. The converse is trivial. It is qualitative only: $v(x)$ can be exponentially small, and (4) bounds it below only by $\vert C\vert^{-3}$ times stop-band growth.
- **(3) PASS as an identity, but it is not a constraint.**
  - **Not exclusive to $C_7$.** $\vert\hat B_1(\xi)\vert^2=4\cos^2(\pi\xi/7)>0$, and $1+S$ is invertible on $\mathbb Z_m$ for **every odd $m$** ($C_5$ included). It fails on even $m$ and on $\mathbb Z$. So the "exists exclusively because $S^7=1$" framing is wrong; the correct statement is "odd cycle".
  - **Information-theoretically vacuous.** $S=C\oplus\{0,1\}^n$ is a bijective reparametrization (zero collision holds because $B_1^n-B_1^n$ differences of $\{0,1\}$ vectors lie in $B_1^n$). Every constraint on $g_S$ comes from $g_C$.
  - **Ghost test `[PROVED]`.** The Lovász tensor ghost $g^{\otimes n}$ (with $g(\pm2)=0.801938$, $g(\pm3)=0.356896$, the same LP as the Section-Gram umbrella) gives $g_S^{\rm ghost}=h^{\otimes n}$ with $h(0)=1$ and $h(\pm1)=\tfrac{1+0.8019}{2}=0.9010\ge\tfrac12$. So **(C1) holds with zero void and the (C2) cube bound $g_S\ge2^{-\mathrm{wt}}$ holds with large margin**. Per the Stage 29/30 audits, the 2-point/power-spectrum statements (C3) `R29-2` are ghost-satisfiable as well. (C4) `R29-1` should be re-checked against the ghost before it is used.
- **(4), (5) PASS.** (4) is the norm of a nonzero algebraic integer. (5) is the bipartite expander-mixing bound for bi-independent coset slices.

**Gap in the low-doubling branch.** The GGMT entropic PFR transfers $d[X;U_{H'}]\le C_7\cdot d[X;X]$ with an absolute constant $C_7\gg1$. Starting from $d_-/n\le0.6655$ this does not land below any usable threshold (for example $0.0535$). The branch, as stated, is `[GAP]`.

**Repair of `Open Lemma 32-3A-Main` `[CONDITIONAL → reformulated]`.**
- All content sits in binary idempotence $\mathbf 1_S^2=\mathbf 1_S$, which is the original problem.
- Replace the "3-wave flux $\mathcal Z+\mathcal Z\to\mathcal A$" with the rigorous object it approximates: the **translation-invariant triple correlation** $t(x,y)=\vert S\cap(S+x)\cap(S+y)\vert/\vert S\vert$.
- Constraints: $0\le t\le\min\{g(x),g(y),g(x-y)\}$, marginals $\sum_yt(x,y)=$ known, and PSD of the level-2 moment matrices. This is the Schrijver/Lasserre-2 3-point relaxation.
- This is exactly where 2-point ghosts can fail, and it is the object already certified in Stage 31's $B_3$-$\mathcal K_1$ SDP ($\Lambda_3(u_1^+)\ge0.0861$, $1/m_3(1)\le35.341$).
- Honest caveat: 3-point bounds are not known to tensorize, so a capacity statement still needs a multiplicativity or amortization lemma.

### 3.2 `Thm 32-3.2`

- **(1) PASS.** I verified the hop pattern directly: $C_0\to C_2\to C_4\to C_6\to C_1$ and $C_1\to C_3\to C_5\to C_0$, with shared $=C_{s+1}$ when $C_r\cap C_{r+2}=\emptyset$. So $K_{\rm loop}$ is bipartite and $\Gamma=0$. This is a valuable diagnosis.
- **(3) PASS.** Birkhoff–von Neumann respects supports. The original Astra6.2 theorem ([ROUTING_ENERGY.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_gluing_census/ROUTING_ENERGY.md)) takes $\max_K$ over the convex hull, so product kernels are legal.
- **(2) CONDITIONAL.**
  - The forcing to the umbrella uses $\sum_\delta M(\delta)\ge\vert C\vert/\vartheta^{n-1}$, together with Lovász-LP uniqueness. Uniqueness is fine.
  - Forcing needs $\vert C\vert\ge(1-\varepsilon)\vartheta^n$. With only $\vert C\vert=\vartheta^ne^{-o(n)}$, $\vert C\vert/\vartheta^{n-1}$ may tend to 0 and nothing is forced.
  - Even if $\Theta=\vartheta$, $\alpha_n/\vartheta^n$ may decay subexponentially. If $\Theta<\vartheta$, no code is tight. So, as stated, the law applies to a possibly empty class.
  - Per-step ratios can exceed $\vartheta$: $\alpha_2/\alpha_1=10/3>\vartheta_7$, which is why `I_10` has $D/A=0.3333<0.3647$.

**Repair R32-4 (Motzkin–Straus Section-Gram law) `[PROVED]`.**
- *Kernel.* Use the copositive $u=1$ kernel: $W_1^{\otimes(n-1)}=I+A_H$ (closed-neighbourhood matrices tensorize under $\boxtimes$).
- *Inequality.* Motzkin–Straus gives $\min_{x\in\Delta}x^\top(I+A_H)x=1/\alpha(H)$. With $m=\sum_r\mathbf 1_{C_r}$ (so $\sum m=\vert C\vert$),
  $$1+2\,\overline{\deg}_2(C)+2\,\overline{\deg}_3(C)\ \ge\ \frac{\vert C\vert}{\alpha(C_7^{\boxtimes(n-1)})}\qquad\Big(=\tfrac{\alpha_n}{\alpha_{n-1}}\text{ for optimal }C\Big),$$
  where $\overline{\deg}_\delta=\frac1{\vert C\vert}\sum_r\sum_{y\in C_r}\vert N_H[y]\cap C_{r+\delta}\vert$.
- *Properties.* This is exact, normalized by $\alpha$ rather than $\vartheta$, and **amortizable** along any chain. Interpolating with $W_u$ for $u\in[u_1,1]$ is the COP($u$) family $m_{n-1}(u)$; its integral is my Thm R30-1. Check: on $C_5(I_5)$ it gives $\overline{\deg}_2\ge0.75$ (actual 1). On `I_10` it gives $\overline{\deg}_2+\overline{\deg}_3\ge1.167$.

**Key reframing from R32-4: branching is a resource, not an obstruction.**
- A high ratio *requires* high cross-section confusability. More confusable edges mean more legal routings, which push $K_{\rm loop}$ towards mixing, which *raises* the certifiable $\Gamma$. So forced branching does not produce a deficit.
- The deficit must come from **parity breaking**: dummies plus odd runs, whose total is exactly $D=7a-2\vert C\vert$.
- Since $\Gamma\le D/a$ and $\Gamma$ is fed only by parity-breaking mass, **routing energy converts forced deficit into a certificate at efficiency $\le1$. It never amplifies.**

**Asymptotic bridge check.**
- *Telescoping.* Pad to $a:=\max_s\vert\widetilde Y_s\vert\le\alpha_{n-1}$ (no need to know $A_{n-1}$). Then $\alpha_n\le\frac{7-\Gamma_n}{2}\alpha_{n-1}$, which telescopes to $\Theta\le\exp\big(\liminf\frac1n\sum_j\ln\frac{7-\Gamma_j}{2}\big)$ ✓.
- **Trap (i) `[PROVED]`.** Padding with a computable surrogate $a=\vartheta^{n-1}$ makes $D/a\ge7-2\vartheta$ *automatically* (Lovász), and any gain becomes only a constant factor $\alpha_n\le(1-c')\vartheta^n$, with no capacity effect. Always pad by the bag maximum.
- **Trap (ii).** $\Gamma_n$ must be bounded for the unknown optimal code at every $n$. That needs a universal structural theorem. On known instances, `I_108` gives $\Gamma=0.2505<0.3647$, insufficient even there. `EF53`'s $0.408$ is on a far-from-optimal code.
- **Trap (iii).** For product codes, $\Gamma(K'\otimes I)=\Gamma(K')$, so amortization over coordinates neither creates nor destroys deficit.
- **Repair target (Open Lemma 32-3B, sharpened).** Prove a **parity-breaking lower bound**. Among 7 cyclically compatible near-maximum bags, the dummies-plus-odd-runs mass is $\ge c\cdot a$ with $c>0.3647$ amortized. Use R32-4 to control branching.
- **First test:** exact (not greedy) MIS-extension of every $Y_s$ for `I_108`, `I_367` and `d6_1108`.

---

## 4. Phase-2 Ranking (Top 3, Honest)

1. **Track 32-2 reformulated (highest leverage, cheapest).**
   - Adopt Conjecture D' with a free $H'$, and use Lemma R32-2 (total-mass peeling) as the front-end. Its S31-2A.2 fusion removes the bad-edge penalty.
   - Close the diagonal class as done (R32-1).
   - Attack **coupled** extensions directly. Compute exact or ILP $\alpha$ against the exact Lovász values $(8.17, 6.27, 5.51, 56.1)$ on the RS toys, to decide whether coupled MDS extensions are real adversaries or Lovász artefacts.
2. **Track 32-1 `Blade` hole-recursion program.**
   - Replace the "$T*q$ for generic $q$" target with the column-driven 3-AP recursion $Z_k=Z_{k-1}\cap(Z_{k-1}\pm u_k)$ and the zonotope-in-holes Target R32-1A ($m_3\le(0.6061-c)d$).
   - Instrument it with the $H_\infty$-deficit identity (R32-3) and the equalizer dual.
   - Treat slice-rank as the candidate all-$d$ engine. Drop `k=0` Form B.
3. **Track 32-3, Mechanism 2 with R32-4.**
   - Run an exact jamming / parity-breaking census on near-optimal small codes, together with the amortizable Motzkin–Straus Section-Gram.
   - Retire Mechanism 1's $S$-layer as a constraint source. Re-house its flux idea as the 3-point / Lasserre-2 triple-correlation relaxation tied to the $B_3$-$\mathcal K_1$ SDP. That needs a tensorization lemma before it can say anything about capacity.

*Hygiene:* CPU-only probe (`CUDA_VISIBLE_DEVICES=""`, ≤4 threads, `PYTHONDONTWRITEBYTECODE=1`). `scratch/` is empty after the run. No edits outside `stage32_softtile_expander_nonlinear/beat2/`.
