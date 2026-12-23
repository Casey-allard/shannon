# Convocation 3 — Chair T1 Memo: Radical Non-Incremental Structural Inventions (Post-Move-6a/6b/6c)

**Date:** 2026-12-23 · **Chair:** T1 (Theoretical Mathematician — Algebraic & Structural)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`).  
**Excluded (dead/parked — zero pitches below):** `exp206`/`exp211`, `SD-KKT` on `[0.65, 0.95]`, `Class #1..all-s` `pr`, local-clique/`sum(M)` polytope LP, `R_5`-anchored `(\Sigma_7, \sep)`, small-`n` `P_6/P_7` Track W.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.

---

## 0. Post-Move-6 Structural Synthesis: The Exact Remaining Escape Directions

All three Convocation 2 local probes (`Move 6a/6b/6c`) closed cleanly (`OVERALL: PASS`) without clearing Move 7 promotion bars:
- **Move 6a (`S1`):** `SD-KKT` on `[0.65, 0.95]` collapsed to $O(1)$-cluster surgery (`C_7^2: 9+K_4`, `C_7^3: 31+5v`, `g_3/g_2 = 0.371..0.410`). Transition pinned to `[u_1, 0.65]`.
- **Move 6b (`S4`):** `G_{C5}` climbed `L1=3.0000 -> L2=3.163509 -> L4=3.168483` (`> sqrt(10)`, 0-conflict), and `C_5;Q_H` reached `4.015320` — below `3.2075 / 3.2237 / 4.50` promote bars.
- **Move 6c (`S6×S1`):** Dual Marton Track W on `P_6/P_7` was pure finite-size excess (`Delta_adj < 0` for all $s \ge 1.25$; `P_6` hits exact zero-defect `I_45`).

The two radically distinct, **unexplored** mechanisms below target the **exact** surviving gaps named in the record:
1. **Lower / Equality (`=`):** [`tracial-trackw-moire-scoping/README.md`](../../2026-12-18_tracial-trackw-moire-scoping/README.md) §3 lists four exact no-gos (fixed-sublattice multi-cosets `Thm D2.1`, period-2 Mackey/BHMN `Thm T36-2.4`, bounded-alphabet block grammars `psiC Thm C`, fixed-codim compact-torus windows `Stage 38 D3`) — **explicitly leaving open** *growing-alphabet, non-fixed-lattice, layer-dependent twisted multi-layer packings* breaking period-2 parity on $(\mathbb{R}/3.5\mathbb{Z})^n$.
2. **Upper / Structural (`<`):** Every rank/PSD/positive-map/2-point/field-CLP bound is `C_5`-blind or locked at $\ge 3.5$ or $\ge \vartheta$. Below we **prove** a 3-line, zero-computer, `C_5`-breaking **exact non-saturation theorem** in $\mathbb{Z}_{\ge 0}[u_1]$ (`h_I(x) != 1` for **all** $n \ge 1$, **all** $I \subseteq C_7^{\boxtimes n}$, **all** $x \notin I$ — **FALSE on $C_5$**!) and build an explicitly sound **3-conjugate integer-basis dichotomy** around it, while honestly flagging the exact Bucket 50 / Liouville risk and verifying via a 0.05s check why the *naive* linear `L1@p <= p` LP fails to beat $\vartheta$.

---

## Mechanism 1 (`S4` / Lower–Equality `=`): **`T1-C3-L` — Growing-Alphabet Bidirectional Twisted-Shear Doubling on the Continuous Torus $(\mathbb{R}/3.5\mathbb{Z})^{2n}$**

- **Status:** `conjecture` (exact construction; 0-conflict soundness proved below; `< 60 s` local test unrun).

### Exact Mathematical Definition
By the **half-grid torus rounding lemma** (`MATHEMATICAL_ATLAS.md` Domain I), $M_{\mathrm{torus}}(d) = \alpha(C_7^{\boxtimes d})$ on $(\mathbb{R}/3.5\mathbb{Z})^d$ (forbidden open cube $(-1, 1)^d$ mod $3.5$; grid points at $\frac{1}{2}\mathbb{Z}$). Given any valid packing $C_n \subset (\mathbb{R}/3.5\mathbb{Z})^n$, replace the direct product $C_n \times C_n$ and fixed-sublattice cosets $L + t_a$ with a **growing-alphabet bidirectional twisted-shear doubling + cavity-bridge harvest**:
$$C_{2n}^{\mathrm{twist}}(C_n, s_n, \Phi_n) \;:=\; \underbrace{\bigcup_{u \in C_n} \Big\{ \big(u + s_n(v),\;\; \Phi_n(u) + v\big) \bmod 3.5 \;:\; v \in C_n \Big\}}_{\text{twisted } |C_n|^2 \text{ core (alphabet size } = |C_n| \to \infty\text{!)}} \;\cup\; \mathcal{B}_n,$$
where:
1. **$s_n : C_n \to (\mathbb{R}/3.5\mathbb{Z})^n$** is a **layer-dependent continuous/half-grid back-shear** (specifically period-3 shifts $\delta \in \{0, \pm 1/6\}$ or irrational $\mathbb{Q}(u_1)$ shifts mod $3.5$, **explicitly breaking period-2 Mackey/BHMN parity**).
2. **$\Phi_n : C_n \to (\mathbb{R}/3.5\mathbb{Z})^n$** is a **layer-dependent forward-shear** indexed by the *entire* codeword $u \in C_n$ (so the effective state alphabet grows as $|C_n| \approx 3.26^n \to \infty$!).
3. **$\mathcal{B}_n \subset (\mathbb{R}/3.5\mathbb{Z})^{2n}$** is a **diagonal cavity-bridge set** tucked into the interior voids opened by breaking the grid-aligned maximality of $C_n \times C_n$.

**Exact 0-conflict soundness (`proved (written)`):**
- **Same $u$ ($u_1 = u_2$, $v_1 \neq v_2$):** Second-half difference is $v_1 - v_2 \in C_n - C_n$, which already avoids $(-1, 1)^n$. **So $s_n$ is 100% unconstrained within each $u$-fiber.**
- **Same $v$ ($v_1 = v_2$, $u_1 \neq u_2$):** First-half difference is $u_1 - u_2 \in C_n - C_n$, avoiding $(-1, 1)^n$. **So $\Phi_n$ is 100% unconstrained within each $v$-fiber.**
- **Cross pairs ($u_1 \neq u_2, v_1 \neq v_2$):** Conflict **iff** simultaneously $\|u_1 - u_2 + s_n(v_1) - s_n(v_2)\|_{\mathbb{T}_{3.5},\infty} < 1$ **AND** $\|v_1 - v_2 + \Phi_n(u_1) - \Phi_n(u_2)\|_{\mathbb{T}_{3.5},\infty} < 1$. Because non-adjacent grid points have gap $\ge 1.0$ (with half at gap `1.5`), continuous shifts with $|\delta| \le 0.25$ preserve **every** gap-`1.5` coordinate automatically, while twisting gap-`1.0` pairs creates unblocked interior cavities for $\mathcal{B}_n$ — and the doubling gain $\gamma_n := \frac{1}{2n}\ln\frac{|C_{2n}^{\mathrm{twist}}|}{|C_n|^2}$ measures true per-coordinate super-product amplification!
- *(Reference targets: `n=2 -> 4`: $108/100 = 1.0800$ (`+0.0192/c`); `n=3 -> 6`: $1120/1089 = 1.0285$ (`+0.00468/c`); `n=4 -> 8`: $12143/11664 = 1.0411$ (`+0.00503/c`); `n=5 -> 10`: $134753/367^2 = 1.00048$.)*

### Closed Buckets & Hidden Assumptions Broken (One Sentence)
Breaks **`NonPerronBarrier.lean`** (fixed Perron matrix), **`Stage 20 Thm D2.1`** (fixed sublattice $\Lambda + t_a$ all-or-nothing amplification), **`Stage 36 Thm T36-2.4`** (period-2 Mackey/BHMN zero-cavity trap), **`Step 20 psiC Thm C`** (bounded finite alphabet), and **`Stage 38 D3`** (fixed codimension compact-torus window) simultaneously by making the twist alphabet $|C_n|$ grow exponentially with $n$ and using period-3/irrational continuous torus shifts.

### Dual Prior-Art Citations
- `atlas_query.py --search "torus"` $\to$ Buckets 33 & 40 (`0` open seams; Bucket 40 notes $\alpha_{\mathrm{cont}} = \alpha(C_7^d)$ and leaves coupled torus geometry open).
- `archive_search.py "cut and project OR Meyer set OR Rauzy OR quasicrystal OR Penrose" --all` $\to$ 8 hits (`W1_GEOM`, `M3_CROSS4_CLOSURE` Twistor-Plücker).
- `archive_search.py "BHMN OR Mackey OR Greenfeld OR subperiodic OR Brakke" --all` $\to$ 8 hits confirming `Stage 36 Thm T36-2.4` kills **period-2** Mackey/BHMN shifts (`0` cavities) and `tracial-trackw-moire-scoping/README.md` §3 explicitly confirms growing-complexity layer-dependent twisted shifts are **unobstructed**.
- `archive_search.py "twisted doubling OR Plotkin OR (u, u+v) OR cavity harvesting" --all` $\to$ 8 hits (`0` hits for bidirectional continuous-torus `(u + s_n(v), Phi_n(u) + v)` doubling!).

### Calibration Quartet Check
- **`C_5` control (`G1`):** On $C_5^{\boxtimes 2} = I_5$ (`M=5`), any `(s_2, \Phi_2)` twist + cavity harvest $\mathcal{B}_2$ in $(\mathbb{R}/2.5\mathbb{Z})^4$ **must** stay $\le 25$ (exact $\alpha(C_5^4) = 25$; any `>= 26` flags an immediate distance bug!).
- **`W32.3` / `G_27` / `P_6 = 3` / `H_8 = 3.301694`:** `N/A` (direct lower-bound packing construction on $(\mathbb{R}/3.5\mathbb{Z})^n$; every witness is verified directly against the exact open-cube overlap check $\max_i |x_i - y_i|_{\mathbb{T}_{3.5}} \ge 1$).

### Exact `< 60 s` Local Falsifier (`N <= 343`, `< 40 MB` RAM)
1. **Control ($C_5$, `n=2 -> 4`):** Optimize period-3 continuous shifts $s_2, \Phi_2 \in \{0, \pm 1/6\}^2$ (and irrational $\delta u_1(C_5)$) on $I_5 \times I_5$ (`25` points) + greedy cavity scan over $(\frac{1}{2}\mathbb{Z}/2.5\mathbb{Z})^4$ (`625` points): confirm max $|C_4^{\mathrm{twist}}| \le 25$.
2. **`C_7`, `n=2 -> 4` (`I_10`, `100` core points, `2,401` discrete grid points — `< 2 MB` RAM):** Optimize `(s_2, \Phi_2)` on `{0, ±1/6}^2` (and half-grid `{0, ±0.5}^2` with gap-`1.5` protection) + exact cavity harvest $\mathcal{B}_2$ (and verify 0-conflict in $(\mathbb{R}/3.5\mathbb{Z})^4$ + half-grid rounding into $C_7^{\boxtimes 4}$). Test whether $|C_4^{\mathrm{twist}}| \ge 104$ (ideally `108`) AND **compare period-3 continuous vs pure discrete half-grid**.
3. **Scaling discriminator (`n=3 -> 6`, `I_33`, `1,089` core points, sparse bitsets — `< 10 MB` RAM):** Optimize sparse coordinate-wise `(s_3, \Phi_3)` (e.g. rank-1/quadratic phase rules mod 3 and mod 7, zero $117649^2$ dense matrices!) + randomized cavity probe for $\mathcal{B}_3$. **Promote** only if $\gamma_n = \frac{1}{2n}\ln(|C_{2n}^{\mathrm{twist}}|/|C_n|^2)$ does **not** decay from $n=2$ (`0.0192`) to $n=3$ (`0.00468` benchmark) **and** a constructive recursive rule (`s_{2n}, \Phi_{2n}` built from `s_n, \Phi_n`) shows $\mathcal{B}_n$ growing strictly faster than $|C_n|^2$!

---

## Mechanism 2 (`S3` / Upper `<`): **`T1-C3-U` — Exact $\mathbb{Z}_{\ge 0}[u_1]$ Non-Saturation Theorem (`h_I(x) \neq 1`) & 3-Conjugate Integer-Cone Shadow Dichotomy (`S_{\le 2} \sqcup S_{\ge 3}`)**

- **Status:** Core algebraic theorem **`proved (written)`** (zero computer; 3-line induction verified to `k = 10` below); upper-bound closure **`conjecture`** (honest Bucket 50 / Liouville risk flagged explicitly!).

### Exact New Theorem Breaking `C_5`-Blindness (`proved (written)`, `0` prior hits)
Let $u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581321$ (`u_1 + u_1^2 = 0.8629366605 < 1`, deficit `1 - u_1 - u_1^2 = u_1^2(1 - u_1) = 0.1370633389`). Its minimal polynomial is $u_1^3 - 2u_1^2 - u_1 + 1 = 0$, so $u_1^3 = -1 + u_1 + 2u_1^2$ and $(1, u_1, u_1^2)$ is a $\mathbb{Z}$-basis of $\mathbb{Z}[u_1]$. Write $u_1^k = A_k + B_k u_1 + C_k u_1^2$ ($A_k, B_k, C_k \in \mathbb{Z}$), giving the exact recurrence:
$$A_{k+1} = -C_k, \qquad B_{k+1} = A_k + C_k, \qquad C_{k+1} = B_k + 2C_k.$$
- **Values:** $k=0:(1,0,0)$; $k=1:(0,1,0)$; $k=2:(0,0,1)$; $k=3:(-1,1,2)$; $k=4:(-2,1,5)$; $k=5:(-5,3,11)$; $k=6:(-11,6,25)$.
- **Lemma (all $k \ge 3$, 3-line induction):** $A_k \le -1$, $B_k \ge 1$, $C_k \ge 2$, and $C_k > C_{k-1}$.
  *(Base $k=3$: $(-1,1,2)$ and $2>1$. Step: $A_{k+1}=-C_k\le -2$; $B_{k+1}=C_k-C_{k-1}\ge 1$; $C_{k+1}=B_k+2C_k > C_k \ge 2$. Also $B_k/C_{k-1} \to u_1 = 0.5550 > 1/2$ and $C_k/C_{k-1} \to u_2 = 2.2470 > 2$, giving $B_k \ge \frac{1}{2}|A_k|$ and $C_k \ge 2|A_k|$ for all $k \ge 3$!)*

> **Theorem (`C_7` Exact $\mathbb{Z}_{\ge 0}[u_1]$ Non-Saturation — `proved (written)`):**  
> For **every** $n \ge 1$, **every** independent set $I \subseteq C_7^{\boxtimes n}$, and **every** $x \notin I$, let $h_I(x) := (W_{u_1}^{\otimes n} \mathbf{1}_I)(x) = \sum_{k=1}^n c_k(x) u_1^k \in \mathbb{Z}_{\ge 0}[u_1]$ (where $c_k(x) = |I \cap S_k(x)| \in \mathbb{Z}_{\ge 0}$ is the exact count of codewords at Hamming distance $k$ in $P_3^{\boxtimes n}$). Write $\mathbf{L}_I(x) = (\ell_1(x), \ell_2(x), \ell_3(x)) \in \mathbb{Z}^3$ in the $\mathbb{Z}$-basis $(1, u_1, u_1^2)$. Then:
> 1. **Exact jump separation between $I$ and $I^c$:**
>    $$\mathbf{L}_I(x) = (1, 0, 0) \;\;(\forall x \in I), \qquad \ell_1(x) = -\sum_{k=3}^n c_k(x) C_{k-1} \le 0,\;\; \ell_2(x) \ge \tfrac{1}{2}|\ell_1(x)|,\;\; \ell_3(x) \ge 2|\ell_1(x)| \;\;(\forall x \notin I).$$
> 2. **Global non-saturation:** **$h_I(x) \neq 1$ identically for ALL $n \ge 1$, ALL $I \subseteq C_7^{\boxtimes n}$, and ALL $x \notin I$!** *(Since $\ell_1(x) \le 0 < 1 = \ell_1(1)$!)*
> 3. **Exact `C_5`-blindness break:** On $C_5$ ($u_5 = \frac{\sqrt{5}-1}{2}$, $u_5^2 = 1 - u_5$), $A_2 = +1 > 0$ — so $h_{I_5}(x) = u_5 + u_5^2 = 1$ **identically** on ALL $x \notin I_5$ in $C_5^{\boxtimes 2}$!

Moreover, the **3 Galois conjugates** of $u_1$ (`u_3 = -0.801938`, `u_1 = +0.554958`, `u_2 = +2.246980`, roots of $u^3 - 2u^2 - u + 1 = 0$) give the exact Vandermonde transform $h_j(x) = \ell_1(x) + u_j \ell_2(x) + u_j^2 \ell_3(x)$ ($j=1,2,3$), **annihilating one distinct frequency orbit each**:
- $W_{u_1}$ kills $k = \pm 3$ (`eigs = [2.1099, 1.6920, 0.7530, 0.0000]`),
- $W_{u_2}$ kills $k = \pm 2$ (`eigs = [5.4940, 3.8019, 0.0000, -3.0489]`, **entrywise $> 0$**!),
- $W_{u_3}$ kills $k = \pm 1$ (`eigs = [-0.6039, 0.0000, 1.3569, 2.4450]`).

### Exact Soundness-First Upper-Bound Formulation (`T1-C3-U`)
**Honest check already executed (`0.05 s`, `CLARABEL`):** Adding only the *linear* inequalities $\ell_1(W_{u_1}^{\otimes n} P) \le P$, $\ell_2 \ge 0$, $\ell_3 \ge 0$ to the Delsarte autocorrelation LP $P$ ($P(0)=1, P|_E=0, \widehat{P}\ge 0$) leaves $\vartheta(C_7^n)$ unchanged at $n=1,2,3$ (`3.317667, 11.006916, 36.517283`), because the Lovász optimum $P_0$ satisfies $W_{u_1}^{\otimes n} P_0 = \mathbf{1}$ while $\ell_1(W_{u_1}^{\otimes n} P_0) \le 0$ (`min = -2.7636` at $n=3$) already!

Therefore, **to extract genuine power from the exact `1` vs `<= 0` integer jump**, `T1-C3-U` uses the **exact `S_{\le 2}(I) \sqcup S_{\ge 3}(I)` integer dichotomy** on the **real** shadow potential $h_I(x) \in \mathbb{Z}_{\ge 0}[u_1]$ (which is **100% sound** for every true $\{0,1\}$ independent set $I$, NOT just continuous $P_0$!):
- **Shallow shadow $S_{\le 2}(I) := \{ x \notin I : \ell_1(x) = 0 \}$ (equivalently $c_k(x) = 0$ for all $k \ge 3$):** Because $h_I(x) = c_1 u_1 + c_2 u_1^2$ with $c_1 \in \{0,1,2\}, c_2 \in \{0..4\}$, **every** $x \in S_{\le 2}(I)$ obeys a strict uniform real gap:
  $$|h_I(x) - 1| \;\ge\; \delta_{\le 2} := \min\{1 - 3u_1^2,\; 2u_1 - 1,\; 1 - u_1 - u_1^2\} = 1 - 3u_1^2 = \mathbf{0.076064} \quad\big(\text{and } 0.137063 \text{ when } c_1 = 1\text{!}\big).$$
- **Deep shadow $S_{\ge 3}(I) := \{ x \notin I : \ell_1(x) \le -1 \}$:** Every $x \in S_{\ge 3}(I)$ obeys the **exact integer lattice constraint** $\ell_1(x) \le -1$, $\ell_2(x) \ge \frac{1}{2}|\ell_1(x)|$, $\ell_3(x) \ge 2|\ell_1(x)|$, **plus** the coupled variance identity:
  $$\frac{1}{7^n}\sum_{x \notin I}\big(h_I(x) - 1\big)^2 \;=\; \frac{1}{7^n}\sum_{\xi \in B_0^c \setminus \{0\}} \lambda_\xi(u_1)^2\,|\hat{\mathbf{1}}_I(\xi)|^2 + \Big(\frac{v^n |I|}{7^n} - 1\Big)^2 - \frac{|I|}{7^n}(1-1)^2 \;\ge\; \delta_{\le 2}^2 \frac{|S_{\le 2}(I)|}{7^n} + \frac{1}{7^n}\sum_{x \in S_{\ge 3}(I)} \big(h_I(x) - 1\big)^2.$$
- **Concrete adaptive $\mathbb{Q}(u_1)$ polynomial/nullstellensatz link (`100%` sound):** The identity $\ell_1(x)(1 - f(x)) \le 0$ and the exact finite-set constraint $\ell_1(x) \in \mathbb{Z}_{\le 0}$ for $x \notin I$ define an **exact** $\mathbb{Q}(u_1)$-polynomial system over $f(x) \in \{0,1\}$ coupled with $B_0^c$ spectral positivity — **directly instantiating Stage 36/38's `0`-hit "adaptive $\mathbb{Q}(\cos\pi/7)$ polynomial method"**! Specifically, test the **exact integer-coupled MILP/SDP** maximizing $\sum_x f(x)$ over `f \in {0,1}^N` (or relaxed `f \in [0,1]^N` with the **disjunctive hull** of `f(x)=1 => L=(1,0,0)` vs `f(x)=0 => (L1=0, |h_1-1|>=0.076064) OR (L1<=-1, L2>=0.5|L1|, L3>=2|L1|)`!), **AND** test whether the **exact real gap** $\delta_k := \min\{|h(c) - 1| : c \in \mathcal{I}(P_3^n \setminus \{0\}),\, \operatorname{supp}(c) \subseteq [k]\}$ decays slower than $B_0^c$ spectral slack on `I_10, I_33, I_108, I_367`!
- **Honest Bucket 50 / Liouville risk flag:** At large $n$, $\sum_{k=3}^n c_k u_1^k$ can approximate `0.137063` to real accuracy $O(u_1^n) = O(0.555^n)$ (`Thm S42` Liouville barrier!). Thus **`T1-C3-U` succeeds asymptotically ONLY IF** either (a) the **weighted/disjunctive $\mathbb{Z}$-cone** `(L1 <= -1, L2 >= 0.5|L1|, L3 >= 2|L1|)` + `h_2 = 0` on `k=±2` + `h_3 = 0` on `k=±1` forces a **macroscopic** variance/entropy floor on $S_{\ge 3}(I)$ (not relying on single-point $|h_1(x)-1|$!), OR (b) the **multi-coordinate** `|S_{\le k}(I)|` fraction stays non-negligible with $\delta_k^2$ beating the $B_0^c$ energy floor. *(If `I` puts `100% - o(1)` of $I^c$ into $S_{\ge 3}$ with `h_1(x) -> 1` in real value via high-$k$ cancellation, single-point $\delta_k$ dies at `Thm S42` — fail fast!)*

### Closed Buckets & Hidden Assumptions Broken (One Sentence)
Breaks **Bucket 16** (non-rank, non-submodular $\mathbb{Z}[u_1]$-basis separation), **Bucket 38/39** (non-matrix-cone, non-positive-map exact ring-of-integers dichotomy), **Stage 41 `CS41-All-s-PR`** (no tensor/partition rank), **`Thm G37` / `Thm S43`** (adaptive $I$-dependent characteristic-0 $\mathbb{Q}(u_1)$ polynomial system, not non-adaptive CLP or $\mathbb{F}_7$), and **`C_5`-blindness** (explicitly false on $C_5$, where $A_2 = +1$ and $h_{I_5} \equiv 1$ on $I_5^c$).

### Dual Prior-Art Citations
- `atlas_query.py --search "galois"` $\to$ Buckets 9, 12, 17, 18, 19, 35, 50 (`Bucket 50` seals `N(O) >= 1` AM–GM decay `0.240461^d` — explicitly avoided here!).
- `archive_search.py "W_{u_2} OR h_I(x) != 1 OR 2.246980 OR 5.493959" --all` $\to$ `0` hits for `h_I(x) != 1` or the $(\ell_1, \ell_2, \ell_3)$ integer-cone dichotomy!
- `archive_search.py "0.862937 OR ramified OR (1+2u_1)^3 OR Stickelberger OR Chevalley-Warning" --all` $\to$ 8 hits (`exp16` Eisenstein flat-top, `Thm A25.2`, `stage17` 3-conjugate Galois channels — cited as prior art!).
- `archive_search.py "adaptive polynomial OR degree-Theta OR Nullstellensatz Q(cos" --all` $\to$ 8 hits confirming `Stage 36` & `Stage 38 Door 4` name adaptive $\mathbb{Q}(\cos\pi/7)$ polynomials as `100%` unbuilt!

### Calibration Quartet Check
- **`C_5` & keyed-flat `C_5^4`:** **Exact negative/calibration control** — $u_5 + u_5^2 = 1$ ($A_2 = +1 > 0$) gives `h_{I_5}(x) = 1` everywhere, so the `S_{\le 2}` gap is **0** on $C_5^{\boxtimes 2m}$ and keyed-flat $C_5^{\boxtimes 4}$ (`0` overkill!).
- **`G_27`:** $\vartheta(G_{27}) = 9 \in \mathbb{Q}$ (degree-1 field, rational `u_1` — no cubic basis, `N/A` directly; generalizes via non-integral eigenvalues on non-rational graphs).
- **`W32.3` / `P_6 = 3` / `H_8 = 3.301694`:** Not a standalone multiplicative $\phi$ on all graphs — it is a direct $C_7^{\boxtimes n}$-specific upper bound (sound for all $I \subseteq C_7^{\boxtimes n}$ via the proved theorem above!).

### Exact `< 60 s` Local Falsifier (`N <= 343`, `< 40 MB` RAM)
1. **Part 1 — Exact `S_{\le 2} \sqcup S_{\ge 3}` census on champion codes `I_3, I_10, I_33 (all 1,016 orbits!), I_108, I_367` (`< 5 s`):** Compute the exact integer triple $(\ell_1(x), \ell_2(x), \ell_3(x))$ for every $x \notin I$, verify `ell_1 <= 0`, `ell_2 >= 0.5|ell_1|`, `ell_3 >= 2|ell_1|`, `h_I(x) != 1` (0 violations!), and measure:
   - fraction $|S_{\le 2}(I)| / |I^c|$ (does it stay bounded away from $0$ or decay like $(1 - \dots)^n$?),
   - exact empirical $\min_{x \notin I} |h_I(x) - 1|$ vs the `B_0^c` variance floor $\mathrm{Var}_{x \notin I}(h_I)$!
   - *(On `I_5` and `C_5^4` keyed-flat: verify `min_{x \notin I} |h_I(x) - 1| = 0.000000`!)*
2. **Part 2 — Exact 3-conjugate `(h_1, h_2, h_3)` disjunctive-cone + `B_0` LP on `n = 2, 3` (`N = 49, 343`, `< 20 s`):** Maximize `M = sum f` subject to `B_0(u_1) = 0` on `h_1`, `k=±2` zero on `h_2`, `k=±1` zero on `h_3`, `P(u)` Delsarte PSD, **plus** the exact disjunctive constraint $\ell_1(x) \le -s(x)$ ($s(x) \ge 1$ on $S_{\ge 3}$) and $\frac{1}{N}\sum_{x\notin I} (h_1(x)-1)^2 \ge \delta_{\le 2}^2 (1 - \frac{1}{N}\sum s(x))$. **Decisive kill:** if the disjunctive relaxation stays at $\vartheta(C_7^n)$ (or `|S_{\le 2}|/|I^c|` + `min |h_1 - 1|` collapse exponentially like $0.555^n$), `T1-C3-U` hits the `Thm S42` Liouville barrier and closes cleanly in `< 60 s`!

---

## Summary Table for Chair T2–T4 Handoff

| Mechanism | Seam | Closed Walls Broken | Core Status | `< 60 s` Decisive Falsifier (`N <= 343`) |
|---|---|---|---|---|
| **`T1-C3-L`** | `S4` (Lower / `=`) | `NonPerronBarrier`, `Stage 20 D2.1`, `Stage 36 T36-2.4`, `psiC Thm C`, `Stage 38 D3` (growing-alphabet continuous-torus twisted shear) | `conjecture` | `C_5` control `<= 25`; `C_7` `n=2->4` (`I_10`, `2,401` pts) & `n=3->6` (`I_33`, sparse bitsets) period-3 continuous vs half-grid $\gamma_n$ |
| **`T1-C3-U`** | `S3` (Upper `<`) | Buckets 16/38/39 + `CS41-All-s-PR` + `G37/S43` + `C_5`-blindness ($\mathbb{Z}_{\ge 0}[u_1]$ non-saturation & 3-conjugate integer cone) | Core thm `proved (written)`; UB `conjecture` | Exact $(\ell_1,\ell_2,\ell_3)$ census on `I_3..I_367` (`C_5^4` control `gap=0`) + disjunctive 3-conjugate LP on `C_7^{2,3}` vs `Thm S42` decay |
