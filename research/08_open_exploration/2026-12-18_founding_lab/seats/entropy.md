# Seat `entropy-scout` — graph entropy, relative/Rényi entropy, entropy-power/SDPI, difference entropy

**Task:** task-2 · tree `tree-e66fae5b61591497` · 2026-12-17  
**Scope:** decide whether an entropy-type functional can be a multiplicative all-$n$ upper bound strictly below $\vartheta(C_7)$ and exactly $\sqrt5$ on $C_5$.  
**Tags:** `[PROVED]` written argument; `[EXACT]` exact/rational or deterministic arithmetic in `checks/entropy/audit_entropy.py`; `[NUMERICAL]`; `[CONDITIONAL]`; `[REFUTED]`; `[IDEA]`. **No corridor movement claimed.**

## 0. Answer in one screen

**No existing member of these five entropy families does the job.** Four of them collapse explicitly to $\vartheta$ or the fractional clique cover $\alpha^*(G)=\chi_f(\overline G)$; the SDPI/entropy-power direction gives lower bounds on code size, not upper bounds; the difference-entropy route is falsified at $n=2$.

| candidate | $C_5$ value | $C_7$ value | verdict |
|---|---:|---:|---|
| Körner graph entropy $H(G,\cdot)$, $\max_P$ | $5/2$ | $7/3$ | $<\alpha(C_7)=3$: not an upper bound; also not multiplicative |
| complement entropy $H(\overline G,\cdot)$, $\max_P$ | $5/2$ | $7/2$ | genuine spectral point $=$ fractional clique cover; $3.5>\vartheta_7$ |
| theta-corner / Marton relative entropy $\lambda$ | $\sqrt5$ | $\vartheta_7$ | reproduces $\vartheta$ exactly; no strict gain |
| Rényi/Sibson channel capacity | $\ge 5/2$ | $\ge 7/2$ | all orders $\alpha$ collapse to $\ge\alpha^*(C_7)=7/2$ |
| cube-smear entropy-power $\mathrm{EPnI}(\beta)$ | $5/2$ | $7/2$ | fixed-$\beta$ asymptotic collapse; fails exact $C_5$ value |
| standard SDPI | — | — | upper-bounds output KL; can only *lower*-bound code size (vacuous constants) |
| difference $H(X-Y)$, $H_2(X-Y)$ | $C_5^2$ exact | $C_7^2$ 10-code | natural bound $H(D)\le n\log\vartheta_7$ is false already at $n=2$ |
| difference min-entropy $H_\infty(X-Y)$ | $=\alpha(C_5)=2$ | $=\alpha(C_7)=3$ | equals $\alpha$, not multiplicative ($\alpha(C_5^2)=5>4$); no strict gain |
| nonlinear SDPI on full-support $W_{s_0}$ (H4) | — | — | `[IDEA/UNEXECUTED]`; no explicit functional exists in the record |

## 1. Pinned definitions and necessary calibration conditions

A finite-graph functional $\Phi$ can be a multiplicative spectral point only if (spectral-point axioms) it is normalized at $K_1$, monotone, additive over disjoint union, $\Phi(G\sqcup H)=\Phi(G)+\Phi(H)$, and multiplicative over strong product, $\Phi(G\boxtimes H)=\Phi(G)\Phi(H)$. If it also upper-bounds $\alpha$, $\Phi\ge\alpha$, then $\Phi(G)\ge\Theta(G)$ for every graph.

Exact values (`audit_entropy.py`): $\vartheta(C_5)=\sqrt5=2.23606797749979$; $\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))=3.3176672073940954$; $\vartheta(\overline{C_7})=7/\vartheta(C_7)=2.109916264174742$. The Lean-certified complement-sacrifice statement (`ShannonC7/ComplementDuality.lean:47-78,104-110`) says for any $\Phi\ge\alpha$ with $\Phi(G\boxtimes H)\le\Phi(G)\Phi(H)$:
$$7\le\alpha(C_7\boxtimes\overline{C_7})\le\Phi(C_7)\Phi(\overline{C_7})\quad\Longrightarrow\quad \Phi(C_7)<\vartheta_7\ \Rightarrow\ \Phi(\overline{C_7})>\frac{7}{\vartheta_7}=\vartheta(\overline{C_7})=2.109916264174742.$$
With the lab-recorded co-homomorphism $\overline{C_7}\le_{\mathrm{co}}C_5$ and $\Phi(C_5)=\sqrt5$, this is the W32.3 window $\Phi(\overline{C_7})\in(2.109916264,\sqrt5]$. A candidate that is globally $\le\vartheta$ cannot succeed: it would force $\Phi(\overline{C_7})\le\vartheta(\overline{C_7})$ and hence $\Phi(C_7)\ge\vartheta_7$. Any genuine entropy candidate must therefore exceed $\vartheta$ on $\overline{C_7}$ while agreeing with $\sqrt5$ on $C_5$.

**Graph entropy.** For a graph $G=(V,E)$ and $P\in\Delta(V)$, the Körner graph entropy is
$$H(G,P)=\min_{a\in\mathrm{STAB}(G)}\sum_{v\in V}P_v\log\frac1{a_v},\qquad \mathrm{STAB}(G)=\mathrm{conv}\{\mathbf1_I:I\subseteq V\text{ independent}\}.$$
This is the CKLMS convex-corner entropy of the stable-set polytope; the equivalent Körner coding definition, complementary graph entropy and Marton's $\lambda$ are used below. **There is no single canonical definition called “Rényi graph entropy” or “relative graph entropy”** (the phrase `relative graph entropy` has 0 hits in the repo FTS index); Section 3 pins the two operational forms tested here.

## 2. Shannon graph entropy collapses to fractional chromatic / fractional clique cover

**`[PROVED]` Fact 1 (minimax and vertex-transitive evaluation).** For every finite graph $G$,
$$\exp\bigl(\max_{P\in\Delta(V)}H(G,P)\bigr)=\chi_f(G),$$
the fractional chromatic number. For vertex-transitive $G$ on $q$ vertices, $\max_P$ is attained at the uniform $U$ and $H(G,U)=\log(q/\alpha(G))$, so $\exp H(G,U)=\chi_f(G)=q/\alpha(G)$.

*Proof.* The average of the incidence vectors of the maximum independent sets is $(\alpha/q)\mathbf1$ (vertex-transitivity makes the average uniform), and this point lies in $\mathrm{STAB}(G)$. For $f(a)=-\sum_v(1/q)\log a_v$, its gradient at this point is the constant vector $-q/\alpha$. Every $a\in\mathrm{STAB}(G)$ has $\sum_v a_v\le\alpha$ (it is an average of independent-set incidence vectors), so convexity gives $f(a)\ge f((\alpha/q)\mathbf1)=\log(q/\alpha)$. Sion's minimax theorem gives $\max_P\min_a\sum P\log(1/a)=\log\chi_f(G)$. ∎

Exact values from the script (bits in parentheses):

| $G$ | $\alpha$ | $\omega$ | $\chi_f=|V|/\alpha$ | $\exp H(G,U)$ | $H(G,U)$ bits | $\exp\max_P H(\overline G,P)=\alpha^*(G)$ |
|---|---:|---:|---:|---:|---:|---:|
| $C_5$ | 2 | 2 | $5/2$ | $5/2$ | 1.321928 | $5/2$ |
| $C_7$ | 3 | 2 | $7/3$ | $7/3$ | 1.222392 | $7/2$ |
| $C_5^{\boxtimes2}$ | 5 | 4 | $25/5=5$ | $5$ | 2.321928 | $25/4=6.25$ |
| $C_7^{\boxtimes2}$ | 10 | 4 | $49/10=4.9$ | $4.9$ | 2.292782 | $49/4=12.25$ |

**`[EXACT]` Additivity/multiplicativity failures.** `STAB` entropy $\exp(\max_P H(G,P))=\chi_f(G)$ is neither additive under disjoint union nor multiplicative under strong product: $\chi_f(G\sqcup H)=\max(\chi_f(G),\chi_f(H))$, and at the smallest control
$$\chi_f(C_5^2)=5\ne\left(\frac52\right)^2=\frac{25}{4},\qquad \chi_f(C_7^2)=\frac{49}{10}\ne\left(\frac73\right)^2=\frac{49}{9}.$$
Also $\exp H(C_7,U)=7/3<3\le\alpha(C_7)$ is not an upper bound at $n=1$. Thus the single-letter graph entropy, at fixed $P$ or maximized over $P$, is not a spectral point and cannot bound $\Theta(C_7)$.

**`[PROVED]` Complement collapse.** Put $F_\mathrm{comp}(G)=\exp(\max_P H(\overline G,P))=\chi_f(\overline G)=\alpha^*(G)$, the fractional clique cover number. It is additive under disjoint union (cliques do not cross components) and multiplicative under strong product; it is the known fractional-clique-cover spectral point. For the cycle powers, $\omega(C_q^{\boxtimes n})=2^n$ and $\chi_f(\overline{C_q^{\boxtimes n}})=q^n/\omega(C_q^{\boxtimes n})=q^n/2^n$, so
$$F_\mathrm{comp}(C_5)=\frac52,\quad F_\mathrm{comp}(C_7)=\frac72,\quad F_\mathrm{comp}(C_q^{\boxtimes n})=\left(\frac q2\right)^n.$$
Hence the only multiplicative part of the graph-entropy family collapses to fractional clique cover: $C_7$ gets $3.5>\vartheta_7$, and $C_5$ gets $2.5\ne\sqrt5$. This is the exact collapse promised in the task, and it matches Cycle 15 (`research/01_spectral_and_upper_atlas/c7_new_math/cycle15/sift/cycle15_sift.md:19-34`).

## 3. Relative/theta-corner entropy and Rényi entropy

**CKLMS/Vrana convex-corner entropy.** For a convex corner $B(G)\subseteq\mathbb R_+^{V(G)}$, put $H_{B(G)}(P)=\min_{a\in B(G)}\sum_vP_v\log(1/a_v)$. Vrana's theorem identifies spectral points with tensor-closed corner functors $B$ satisfying (C1)-(C4), with $\log f(G,P)=H_{B(G)}(P)$ and $f(G)=\max_P f(G,P)$ (`research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:162-171`, `research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/cycle8_banach.md:20-30`). On a vertex-transitive graph, concavity plus automorphism invariance forces the maximizer to be uniform; equivalently $f(G)=H_{B(G)}(U)=1/\mu(G)$ where $\mu(G)=\max\{\mu:\mu\mathbf1\in B(G)\}$. Known corners: stable-set $\to\chi_f$, theta body $\to\vartheta$, vertex-packing/clique $\to\alpha^*$, Haemers $\to H_f$. For $B=\mathrm{TH}$, Marton's probabilistic theta $\lambda$ has $\max_P\lambda=\log\vartheta$, is additive over product laws, and
$$\lambda(C_5,U)=\log\sqrt5,\qquad \lambda(C_7,U)=\log\vartheta(C_7).$$
So the theta-corner/relative entropy is *exactly* $\vartheta$, not a strict improvement. A new corner $B$ with $\Phi_B(C_5)=\sqrt5$ and $\Phi_B(C_7)<\vartheta_7$ would be a new spectral point and must obey Section 1's W32.3 window; this is the genuine open target, not an existing theorem.

**Rényi/Sibson channel entropy.** For any classical channel $W$ compatible with $G$ (each output preimage is a clique), Stage 14's universal collapse (Theorem U1, `research/02_discovery_stages/stage14/seminar/pos1_ub_corner.md:56-60`) gives, for every $\alpha\in(0,\infty)$, $\exp C_\alpha(W)\ge\alpha^*(G)=\chi_f(\overline G)$. For the symmetric edge channel $W_q$ of $C_q$ (outputs are the $q$ edges, $W(e\mid v)=1/2$ on the two endpoints), exact Sibson evaluation gives
$$I_\alpha(U_q;W_q)=\frac{\alpha}{\alpha-1}\log\sum_e\Bigl(\sum_v\frac1qW(e\mid v)^\alpha\Bigr)^{1/\alpha}=\log\frac q2\qquad(\alpha\ne1),$$
and we verified this at $\alpha\in\{0.1,0.25,0.5,2,5,20\}$ to $10^{-11}$ for $q=5,7$. Thus every Rényi order yields $2.5$ on $C_5$ and $3.5$ on $C_7$. Rényi tilts of a convex-corner entropy likewise reduce at the uniform point $P=U$, $a=\mu\mathbf1$ to $\log(1/\mu)$; Stage 11/14 already screened these (`research/02_discovery_stages/stage11/seminar/pos1_e4.md:72-78`, `research/02_discovery_stages/stage14/seminar/pos2_ub_corner.md:19-28`). No Rényi variant returns $\sqrt5$ on $C_5$.

## 4. SDPI and entropy power

**Standard SDPI.** For a Markov kernel $W$ with uniform stationary law, $\eta(W)=\sup_{P\ne Q}D(PW\|QW)/D(P\|Q)$ satisfies $D(PW\|U)\le\eta D(P\|U)$. Let $W_n$ be additive noise by $U_n\sim\mathrm{Unif}(\{0,1\}^n)$ on $\mathbb Z_q^n$; Stage 29 gives the exact 1-D constant $\eta_7=\cos^2(\pi/7)=0.8117449$ (`research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_b_mg_sheaf/S29_B_MG_ANTIPODAL_SHEAF.md:36-41`); the same symmetric-channel formula for $q=5$ gives $\eta_5=\cos^2(\pi/5)=0.6545085$ (we checked it numerically). If $X\sim\mathrm{Unif}(I)$ for an independent set $I$ of size $M$ in $C_q^n$ and $Y=X+U_n$, then
$$D_X=\log\frac{q^n}{M},\qquad D_Y=\log\frac{q^n}{2^nM}=D_X-n\log2,$$
so SDPI gives $(1-\eta)D_X\le n\log2$, i.e. $M\ge q^n\exp(-n\log2/(1-\eta))$. For $q=7$ this is $M^{1/n}\ge0.1762<1$ and for $q=5$ $0.6725<1$: completely vacuous (both below the trivial $|I|\ge1$). The direction is structural: SDPI upper-bounds the output KL; $D_X$ decreases with $M$, so this can only lower-bound $M$, never upper-bound it. On the exact $C_5^2$ 5-code the ratio $D_Y/D_X=0.13865\le\eta_5$; on the $C_7^2$ 10-code it is $0.12770\le\eta_7$.

**Entropy-power inequalities** bound the entropy of a sum from below (e.g. $N(X+Y)\ge N(X)+N(Y)$ in the continuous case); the independent-set constraint needs an upper bound on output entropy/support, the opposite direction. The standard EPI cannot yield an upper bound on $|I|$.

**Cube-smear EPnI (the concrete nonlinear entropy-power object in the record).** Define $F_n(\beta)=\max_{p\in\Delta(\mathbb Z_q^n)}[H(p)-\beta H(X\mid X+U)]$, $U\sim\mathrm{Unif}(\{0,1\}^n)$. At $\beta=1$, $F_n(1)=n\log(q/2)$ (uniform $p$ makes the output uniform; output entropy is at most $\log q^n$), so the rate is $2.5$ on $C_5$ and $3.5$ on $C_7$: it already fails the requirement $\sqrt5$ on $C_5$. More strongly, Stage 38's `Thm CS38-D5-1` (`research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D5_CUBESMEAR_EPNI_AND_COP_DUALS.md:64-88`) proves $\lim_{n\to\infty}F_n(\beta_n)/n=\log(q/2)$ for every fixed $\beta\ge1$ (indeed every $\beta_n$ with $\beta_n=o((1-2\delta/q)^{-n})$). Thus no fixed-$\beta$ multiplicative rate equals $\sqrt5$ on $C_5$; letting $\beta\to\infty$ recovers $\alpha_n$ and gives $\Theta$ tautologically.

**Full-support $W_{s_0}$ nonlinear SDPI (H4 / H22-011).** The record contains no explicit functional, only the proposed target (`research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:46-51`; `PROBLEM_ANATOMY_PHYSICS.md:127-132`). It remains `[IDEA/UNEXECUTED]`. A candidate must first supply an actual all-$n$ inequality; to become a multiplicative upper bound it must satisfy the spectral-point/calibration tests of Section 1, including W32.3 and the exact $C_5$ value. Without that it is not a bound, and I do not upgrade it to one.

## 5. Difference entropy / Ruzsa distance

For $X,Y$ iid with law $P$ supported on an independent set $I$ of $C_q^n$, put $D=X-Y$, $M=|I|$, $d_-[X;X]=H(D)-H(X)$ (Ruzsa distance). Since $D$ avoids the open box $\{0,\pm1\}^n\setminus\{0\}$, $D$ is supported on at most $S_n=q^n-3^n+1$ outcomes. Also $H(D)\ge H(D\mid Y)=H(X)=\log M$ and $H_\infty(D)\le\log M$. The support-only entropy route gives only $\log M\le H(D)\le\log S_n$, i.e. $M\le S_n$, whose $n$-th-root rate is $7$ for $C_7$ (and $5$ for $C_5$), far above $\vartheta_7$.

Exact statistics of the relevant codes (`audit_entropy.py`); below $H,H_2,H_\infty$ are in nats:

| code | $M$ | $|\mathrm{supp}D|$ | $S_n$ | $H(D)$ | $H_2(D)$ | $H_\infty(D)$ | $d_-$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_5$, uniform on $\{0,2\}$ | 2 | 3 | 3 | 1.039721 | 0.980829 | 0.693147 | 0.346574 |
| $C_5^2$ diagonal 5-code $\{(t,2t)\} $ | 5 | 5 | 17 | 1.609438 | 1.609438 | 1.609438 | 0 |
| $C_7$, uniform on $\{0,2,4\}$ | 3 | 5 | 5 | 1.522955 | 1.450010 | 1.098612 | 0.424343 |
| $C_7^2$ 10-code (below) | 10 | 33 | 41 | 3.265692 | 3.092243 | 2.302585 | 0.963107 |

The $C_7^2$ code used is $(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)$, verified independent by the script.

- **`[EXACT/REFUTED]` Smallest falsifier for the Shannon difference-entropy route.** At the $C_7^2$ 10-code, $H(D)=3.265692>2\log\vartheta_7=2.398524$ (margin $0.867168$) and $H_2(D)=3.092243>2.398524$ (margin $0.693719$). Since $H(D)\ge\log M$, the natural inequality $H(D)\le n\log\vartheta_7$ (which alone would imply $M\le\vartheta_7^n$) is **false on an actual maximum code at $n=2$**. This is the smallest falsifier I found.
- **`[EXACT]` Ruzsa distance zero.** The $C_5^2$ diagonal code is the subgroup $\{(t,2t)\}$ of $\mathbb Z_5^2$, so $I-I=I$, $H(D)=\log5=\log M$, and $d_-[X;X]=0$. Any proposed positive lower bound on Ruzsa doubling (or any step needing $d_-[X;X]>0$) is killed by the exact $n=2$ optimizer.
- **`[PROVED]` Difference min-entropy equals $\alpha$ for every graph.** For any $P$ supported on $I$, $P(D=0)=\sum_i p_i^2\ge1/|I|$ gives $\exp H_\infty(D)\le|I|\le\alpha(G)$. For uniform $P$ on a maximum independent set of size $M$, every difference has at most $M$ representations, so $\max_d P(D=d)=P(D=0)=1/M$ and $H_\infty(D)=\log M$. Hence $\sup_P e^{H_\infty(D)}=\alpha(G)$. This is a lower bound on code size and, on $C_5$, $\alpha(C_5^2)=5>2^2$ shows it is not multiplicative; its Fekete rate is $\Theta$ itself, no strict gain.

## 6. Conditional theorem / what a genuinely new definition must satisfy

The sharp surviving statement is conditional and is the useful output for the lead:

> **`[PROVED/CONDITIONAL]` W32.3 filter.** Let $\Phi$ be any candidate entropy/graph functional with $\Phi(G)\ge\alpha(G)$ and $\Phi(G\boxtimes H)\le\Phi(G)\Phi(H)$. If $\Phi(C_5)=\sqrt5$ and $\Phi(C_7)<\vartheta_7$, then $\Phi(\overline{C_7})>\vartheta(\overline{C_7})=7/\vartheta_7=2.10991626417$ and the lab window puts it in $(2.109916264,\sqrt5]$. If $\Phi\le\vartheta$ on all finite graphs, the strict gap is impossible. Hence every new entropy/SDPI definition must be tested at $\overline{C_7}$ before $C_7$.

Checklist imposed on any new definition (including a new convex-corner functor $B$ or a full-support-$W_{s_0}$ nonlinear SDPI): (i) specify $H_{B(G)}(P)$/channel law exactly for all $n$; (ii) prove additivity under $\sqcup$ and multiplicativity under $\boxtimes$ on the nose, not only on a product ansatz; (iii) check $C_5=\sqrt5$ (not $5/2$), $C_7<\vartheta_7$, $C_7\ge3.2588407547461085$; (iv) check W32.3 and $\overline{C_7}$; (v) falsify on the $C_5^2$ 5-code, the $C_7^2$ 10-code, and the exact $C_5^4$/$C_7^3$ codes. No definition in this seat is promoted as a proven bound.

## 7. Prior-art FTS log and reproducibility

Direct SQLite FTS5 queries (`memory/ARCHIVE_INDEX.sqlite`, script `checks/entropy/archive_fts_entropy.py`, output `archive_fts_entropy.txt`) found: `graph entropy` → `cycle15_sift.md:19-34` (Körner/MKS, all $3.5$), `c7_discovery_lab/seats/field-information.md:24-30`; `fractional clique cover` → `socratic_step19_blackboard/blackboard/r3_dual_prover.md:74-75`, `ShannonC7/StructuralBounds.lean:518-537`; `Körner` → Cycle 15; `entropy power`/`SDPI`/`nonlinear SDPI` → `WALL_AUTOPSY.md:46-51`, `PROBLEM_ANATOMY_PHYSICS.md:127-132`, Stage 38 `D5_CUBESMEAR_EPNI_AND_COP_DUALS.md:49-88`, Stage 29 `S29_B_MG_ANTIPODAL_SHEAF.md:26-56`; `Renyi` + `graph entropy` → `stage11/seminar/pos1_e4.md:72-78`, `stage14/seminar/pos2_ub_corner.md:19-28`; `convex corner` + entropy → `cycle8_banach.md:20-30`, `spectral_synth/README.md:162-171`; `W32.3` → `ShannonC7/ComplementDuality.lean:47-78`; `difference entropy` → only unrelated `research/04_specialized_attacks/linear_code_gateway/linear_ub/REPORT_LINEAR_UB.md:11-32` (no prior difference-entropy route); `relative graph entropy` → 0 hits. Prior art is diagnostic: cycle15 already recorded the $3.5$ Körner collapse; this seat adds the explicit additivity/multiplicativity failures, exact Rényi/Sibson evaluation, SDPI direction calculation, and the $C_7^2$ difference-entropy falsifier.

**Reproduce:**

```bash
python3 -B -W error research/08_open_exploration/2026-12-18_founding_lab/checks/entropy/audit_entropy.py
python3 -B -W error research/08_open_exploration/2026-12-18_founding_lab/checks/entropy/archive_fts_entropy.py
```

`audit_entropy.py` asserts all exact rational identities and numerical claims; it writes `audit_entropy_results.json`. The FTS script writes only the query log under `checks/entropy/archive_fts_entropy.txt`. No other seats or shared files were modified.
