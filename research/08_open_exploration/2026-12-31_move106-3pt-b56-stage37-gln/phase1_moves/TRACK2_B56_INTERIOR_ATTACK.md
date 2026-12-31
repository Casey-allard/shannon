# Track 2 (`S4`): `B56` Strict Non-Expander Interior over $\mathbb{F}_7$ and $\mathbb{F}_{49}$

**Campaign:** Move 106 (`2026-12-31_move106-3pt-b56-stage37-gln`) · **Milestone:** 2 · **Seam:** `S4` (True Asymptotic Equality, $\Theta(C_7) = \vartheta(C_7)$)  
**Source Baseline:** `c0437acb564ddc4ce5770a012333e9004f415705` (`origin/main`)  
**Builds on:** [`TRACK2_B56_JOINT_CORRIDOR.md`](../../2026-12-31_move105-multilayer-3pt-b56-unpinned/phase1_moves/TRACK2_B56_JOINT_CORRIDOR.md), [`TRACK3_CROSS_DISCIPLINARY_UNPINNED.md`](../../2026-12-31_move105-multilayer-3pt-b56-unpinned/phase1_moves/TRACK3_CROSS_DISCIPLINARY_UNPINNED.md) (§3), [`TRACK3_B56_EXTRACTION_QUOTIENTS.md`](../../2026-12-31_move104-continuous-trackm-posterior-extraction/phase1_moves/TRACK3_B56_EXTRACTION_QUOTIENTS.md), [`EXTRACTION.md`](../../2026-12-27_move98-quotient-fibers/EXTRACTION.md), [`G03-REVIEW.md`](../../2026-12-27_move98-quotient-fibers/G03-REVIEW.md), [`BOUNDARIES.md`](../../2026-12-27_move98-quotient-fibers/BOUNDARIES.md)  
**Standalone Verifier:** [`checks/check_track2_b56_interior.py`](../checks/check_track2_b56_interior.py) · **Witnesses & Dual Certificates:** [`data/track2_b56_interior.json`](../data/track2_b56_interior.json)

---

## 1. Prior-Art Lookup, Broken Closed Assumptions & Implication Challenge (`AGENTS.md` Rule 2)

### 1.1 Dual Prior-Art Lookup & Broken Closed Assumptions
- **Queried:** `scripts/atlas_query.py --open-seams`, `scripts/atlas_query.py --search "B56 sign-rank Forster PFR F_49"`, and `scripts/archive_search.py "B56 sign-rank Forster F_49"` and `"Thinned C_5^m"`.
- **Prior-Art Hits:** Move 105 `TRACK2_B56_JOINT_CORRIDOR.md` (Theorems 2.1–2.5 & 3.1 isolating the sole open regime $b \ge (1+\delta(\epsilon))\log_2 N$, $s_q \ge 2\epsilon \log_q N$ and non-expanders $\eta = \Omega((\log N)^{-(q-1)/2-1/2})$, breaking 6 single-invariant routes, and finding `w6_b6_s4` / `w7_b7_s4` at $b \le 7, s = 4$); Move 105 `TRACK3` ($L_2(n) = e^{o(n)} \iff \mathrm{B56}(\mathbb{F}_{49})$); Move 104 `TRACK3` & Move 98 `EXTRACTION.md` / `G03-REVIEW.md` / `BOUNDARIES.md`.
- **Broken Closed Assumptions:**
  1. *(2a)* Moves beyond Move 105's single-invariant audit by testing **simultaneous** joint coupling between $\mathrm{sign\text{-}rank}(A_{\overline{G}} - A_G - I) \le 2b+1$ (Subcube-Helly geometry) and $\mathrm{rank}_{\mathbb{F}_q}(P) \le 1 + s_q^{q-1}$ ($P_{xy} = 1 - \omega_q(u(x), u(y))^{q-1}$), while rigorously deriving the exact lower bounds on $s_q(C_5^{\boxtimes m}[S])$ and pinning down the exact structural/communication barrier.
  2. *(2b)* Breaks Move 105's $b \le 7, s = 4$ finite search ceiling by executing bit-sliced OpenMP C++ (`g++ -O3 -march=native -fopenmp`) + `OR-Tools CP-SAT` + `HiGHS` dual audits on `wick` across $b \in [6, 16]$ and $s \in \{4, 6, 8\}$ over both $\mathbb{F}_7$ and $\mathbb{F}_{49}$, testing cloning (`G \boxtimes K_k`), reuse-first projective clique coloring, middle-layer subcube families $L(b, w)$, and $\mathbb{F}_{49}$-complexified products (`G \boxtimes G`).

### 1.2 Implication Challenge
- **Quantifiers & Rates:** `B56` over $\mathbb{F}_q$ ($q \in \{7, 49\}$) asserts $\forall \epsilon > 0\,\exists C_\epsilon\,\forall G=(V,E),\; \log(N/\alpha(G)) \le \epsilon(b(G) + s_{\mathbb{F}_q}(G)) + C_\epsilon$.
- **Outcome (2a):** Proving `B56` over $\mathbb{F}_{49}$ settles $L_1(n) = e^{o(n)}$ and $L_2(n) = e^{o(n)}$ (collapsing pinned-$h$ two-check quotients via $\chi_f \le L_1 L_2$ and bounding unpinned $\chi_f \le L_1^8 L_2$), a **strictly one-way `S4` closure** that does not imply $\Theta(C_7) < \vartheta(C_7)$. Conversely, proving a precise structural barrier isolates what additional $Q_H^n$ structure (if any) a proof of $L_1, L_2 = e^{o(n)}$ must use.
- **Outcome (2b):** Exponential growth of $\ln(N/\alpha)/(b+s)$ as $b+s$ grows from $10$ to $16\text{--}24$ would refute `B56` (impacting $\Theta(C_7)$ only if a family embeds natively into $Q_H^n$ at rate $t = \vartheta_7^3/7 \approx 5.2167554$). Conversely, subexponential decay / polynomial ceilings establish the exact finite-vs-asymptotic mechanism blocking amplification.

---

## 2. Part (2a): Joint Coupling Proof Attack & Exact Structural Barrier

### 2.1 Why Thinned $C_5^{\boxtimes m}[S]$ Fails $s_q = O(\log N)$ (`proved (written proof)`)

In Move 105 (and `G03-REVIEW.md`), $G = C_5^{\boxtimes m}[S]$ on a uniformly random $N$-subset $S \subseteq \mathbb{Z}_5^m$ with $N = \lfloor 5^{13m/25} \rfloor$ satisfies $b(G) \le 3m = O(\log N)$, $\omega(G) \le 24$ w.h.p., and $\alpha(G) \le 5^{m/2} = N^{25/26}$. We separate what is unconditionally proved for $C_5^{\boxtimes m}[S]$ from what holds in the edge-independent random graph model:

**Theorem 2.1 (Lower Bounds on $s_q(C_5^{\boxtimes m}[S])$ vs. $G(N,p)$ Matrix-Rank Explosion).**
1. *(Deterministic chromatic bound on $C_5^{\boxtimes m}[S]$):* For every $m \ge 1$ and **every** $S \subseteq \mathbb{Z}_5^m$ of cardinality $N = \lfloor 5^{13m/25} \rfloor$, $\alpha(C_5^{\boxtimes m}[S]) \le \alpha(C_5^{\boxtimes m}) \le \vartheta(C_5)^m = 5^{m/2}$, so $\chi(C_5^{\boxtimes m}[S]) \ge N / 5^{m/2} \ge 5^{m/50} - 1 = \Omega(N^{1/26})$. By Move 105 Theorem 2.1 ($\chi(G) \le q^{s_q/2} + 1$),
   $$s_q(C_5^{\boxtimes m}[S]) \ge 2 \log_q(5^{m/50} - 2) = \frac{m}{25}\log_q 5 - o(1) = \Omega(\log N).$$
   Thus $C_5^{\boxtimes m}[S]$ unconditionally rules out $s_q = o(\log N)$ (and $s_q = O(1)$), though $\chi$ alone only gives $\Omega(\log N)$.
2. *(Matrix-rank explosion in density-matched $G(N, p)$):* Consider the edge-independent random graph $G(N, p)$ with $N = \lfloor 5^{13m/25} \rfloor$ and $p = (3/5)^m \approx N^{-0.6104}$. For any $N \times N$ matrix $P \in \mathbb{F}_q^{N \times N}$ of rank $r$ satisfying $P_{xx} = 1$ and $P_{xy} = 0$ on $E(G)$, let $H_P := \{\{x, y\} : P_{xy} \neq 0 \text{ or } P_{yx} \neq 0\}$. Any clique $K$ of $\overline{H_P}$ restricts $P$ to $I_{|K|}$, so $\omega(\overline{H_P}) \le r$. By Turán's theorem, $|E(H_P)| \ge \frac{N^2}{2r} - \frac{N}{2}$. Since $E(G) \cap E(H_P) = \emptyset$,
   $$\Pr_{G \sim G(N, p)}[E(G) \cap E(H_P) = \emptyset] = (1 - p)^{|E(H_P)|} \le \exp\!\left(-p\left(\frac{N^2}{2r} - \frac{N}{2}\right)\right).$$
   Because there are at most $q^{2Nr}$ matrices $P = UV^\top$ of rank $\le r$ over $\mathbb{F}_q$, a union bound forces $2Nr \ln q \ge \Omega(p N^2 / r)$ w.h.p., i.e., $\mathrm{minrk}_{\mathbb{F}_q}(\overline{G(N,p)}) = \Omega(\sqrt{pN/\log q}) = \Omega(N^{0.1948}) = 5^{\Omega(m)}$ and via $\mathrm{rank}_{\mathbb{F}_q}(P) \le 1 + s_q^{q-1}$:
   $$s_q(G(N,p)) \ge \Omega\!\big(N^{0.1948 / (q-1)}\big) = 5^{\Omega(m)} \quad \text{w.h.p.}$$
3. *(Exact coordinate-slice correlation gap for $C_5^{\boxtimes m}[S]$):* The naive i.i.d. union bound in (2) does **not** transfer directly to $C_5^{\boxtimes m}[S]$ because $\binom{5^m}{N} \approx 5^{0.48 m N}$ already matches $q^{O(mN)}$ at $s_q = \Theta(m)$ while $C_5^{\boxtimes m}$ has correlated non-edge coordinate slices $\{0\}\times \mathbb{Z}_5^{m-1}$ vs $\{2\}\times \mathbb{Z}_5^{m-1}$ (giving $\Pr_\pi[E(K_{N/2,N/2}) \cap E(C_5^{\boxtimes m}) = \emptyset] \ge 5^{-N}$ and deterministic upper bound $\mathrm{minrk}_{\mathbb{F}_q}(\overline{C_5^{\boxtimes m}[S]}) \le \chi(C_5^{\boxtimes m}) \le 5^{\lceil m/2\rceil}$). Verified on $m = 4, 5, 6$ in `check_track2_b56_interior.py` (`N = 28, 65, 151`; exact $\alpha = 12, 25, 52$; edge densities `0.1455 -> 0.0784 -> 0.0445`).

### 2.2 Exact Joint Invariants & Hadamard–Subcube Rigidity (`proved (written proof)`)

On the clique-fiber normal form $V_0 \subseteq \{-1, 0, +1\}^b$ ($N_0 \ge N / (1 + s_q^{q-1})$) with $u : V_0 \to \mathbb{F}_q^{2k}$ ($s_q = 2k$), two exact matrix representations hold **simultaneously**:
1. **Subcube-Helly sign matrix:** $S := A_{\overline{G[V_0]}} - A_{G[V_0]} - I_{N_0} \in \{-1, +1\}^{V_0 \times V_0}$ satisfies $\mathrm{sign\text{-}rank}(S) \le 2b + 1$ (via $2m(x,y)-1 = \sum_{c=1}^b (t(x)_c^2 t(y)_c^2 - t(x)_c t(y)_c) - 1$) and $\mathrm{VC}_{\text{closed}}(G[V_0]) \le \lfloor b \log_2 3 \rfloor$.
2. **Symplectic edge-annihilating matrix:** $P_{xy} := 1 - \omega_q(u(x), u(y))^{q-1} \in \mathbb{F}_q^{V_0 \times V_0}$ satisfies $P_{xx} = 1$, $P_{xy} = 0$ on **all** edges $\{x, y\} \in E(G[V_0])$, and $\mathrm{rank}_{\mathbb{F}_q}(P) \le 1 + \binom{s_q+q-2}{q-1} \le 1 + s_q^{q-1}$.
   - **Crucial precision (`P` vs. `J - A_G`):** On non-edges $\{x, y\} \in E(\overline{G[V_0]})$, $P_{xy}$ is **free** ($P_{xy} = 1$ iff $\omega_q(u(x), u(y)) = 0$, $P_{xy} = 0$ iff $\omega_q(u(x), u(y)) \neq 0$). Directly verified on Move 105's witnesses: on `w6_b6_s4` (`223v`), **`13,511 / 14,204` (`95.1%`)** of non-edges have $\omega_7 \neq 0$, giving $\mathrm{rank}_{\mathbb{F}_7}(P) = 34 \ll \mathrm{rank}_{\mathbb{F}_7}(J - A) = 222$; on `w7_b7_s4` (`271v`), **`20,377 / 21,494` (`94.8%`)** of non-edges have $\omega_7 \neq 0$, giving $\mathrm{rank}_{\mathbb{F}_7}(P) = 37 \ll \mathrm{rank}_{\mathbb{F}_7}(J - A) = 270$.

**Theorem 2.2 (Joint Hadamard–Subcube Rigidity).**
*Let $B \in \{0, 1\}^{V_0 \times 2^b}$ be the subcube–orthant incidence matrix ($B_{x, \sigma} = 1 \iff \sigma \in H(x)$). Over $\mathbb{F}_q$ (odd $q$),*
$$P \circ (B B^\top) = \mathrm{diag}\big(2^{b - w(x)} : x \in V_0\big) \in \mathrm{GL}_{N_0}(\mathbb{F}_q).$$
*Hence $\mathrm{rank}_{\mathbb{F}_q}(B B^\top) \ge \mathrm{minrk}_{\mathbb{F}_q}(G[V_0]) \ge \frac{N_0}{\mathrm{rank}_{\mathbb{F}_q}(P)} \ge \frac{N_0}{1 + s_q^{q-1}}$ (and $N_0 \le 2^b (1 + s_q^{q-1})$).*

*Proof.* For $x = y$, $P_{xx} = 1$ and $(BB^\top)_{xx} = |H(x)| = 2^{b - w(x)} \not\equiv 0 \pmod p$ (since $p \neq 2$). For $x \neq y$: if $\{x, y\} \in E(G[V_0])$, then $P_{xy} = 0$; if $\{x, y\} \notin E(G[V_0])$, then $H(x) \cap H(y) = \emptyset$, so $(BB^\top)_{xy} = |H(x) \cap H(y)| = 0$. Thus $P \circ (B B^\top)$ is invertible diagonal of rank $N_0 \le \mathrm{rank}_{\mathbb{F}_q}(P) \cdot \mathrm{rank}_{\mathbb{F}_q}(B B^\top)$. Replacing $BB^\top$ by any $\mathbb{F}_q$-matrix $Q$ with $Q_{xx} = 1$ and $Q_{xy} = 0$ on non-edges yields $P \circ Q = I_{N_0}$ and $\mathrm{minrk}_{\mathbb{F}_q}(G[V_0]) \ge N_0 / (1 + s_q^{q-1})$. $\square$

### 2.3 Five Joint Coupling Routes Audited & Exact Barrier (`proved (written proof)` + `computer-assisted`)

We tested all five joint coupling mechanisms on the interior $b \ge (1+\delta(\epsilon))\log_2 N$, $s_q \ge 2\epsilon \log_q N$ and verified them across `w6_b6_s4`, `w7_b7_s4`, `C_5^2`, `G_27`, and `ER_7`:

| Joint Coupling Route | Best Bound Extracted | Exact Structural / Communication Barrier in Interior |
|---|---|---|
| **1. Forster / Discrepancy / UPP + $\mathrm{rank}_{\mathbb{F}_q}(P)$** | $r_\pm(S) \ge N / \|S\|_2$; $\mathrm{UPP}(S) \le \log_2(2b+1)$. | **Vacuous on sparse / clustered graphs:** whenever $\bar{d}_G \le (1/2 - c)N$, $\|S\|_2 \ge \frac{1}{N}\mathbf{1}^\top S\mathbf{1} \ge 2cN$, so $N/\|S\|_2 \le 1/(2c) = O(1)$! Verified: $N/\|S\|_2 = 3.047$ (`w6_b6_s4`), $3.301$ (`w7_b7_s4`), $2.575$ (`C_5^2`), $3.375$ (`G_27`), $1.451$ (`ER_7`). Moreover, $P$ vanishes on $95\%$ of non-edges, decoupling $\mathrm{rank}_{\mathbb{F}_q}(P) = 34$ from $\mathrm{rank}_{\mathbb{F}_7}(J - A) = 222$. |
| **2. Marton–PFR / Slice-Rank on $(t, u)$** | Matrix rank $\le 1 + s_q^{q-1}$ caps $\omega(G)$; `1+z` mod $z^{q^a}$ bounds $q^a \mid m(x,y)$. | **Wrong arity & projective invariance:** Slice-rank constrains diagonal $3$-tensors, whereas $P_{xy}$ is a $2$-tensor only binding on $E(G)$. Detecting $m(x,y) = 0$ via $(1+z)^{m(x,y)}|_{z=-1}$ needs degree $> b$, giving rank $3^b > N$. Marton–PFR fails because $t(x)$ uses coordinate-wise partial order ($t_c t'_c \neq -1$, not $\mathbb{F}_3^b$ addition) and $u(x)$ is **projective** (invariant under arbitrary $\lambda_x \in \mathbb{F}_q^*$ rescaling, zero additive doubling). |
| **3. Cheeger / Non-Expander Decomposition** | Spectral exclusion forces $\eta = \Omega((\log N)^{-(q-1)/2 - 1/2})$ (or $\Omega(1/\sqrt{\log N})$). | **No sparse cut at $\eta = o(1)$ & full-rank faces:** At $\eta = \Theta(1/\sqrt{\log N})$, Cheeger's inequality gives $h(G) \le \sqrt{2(1 - \eta)} = \Omega(1)$ (no sparse cut exists!). Even on genuine cuts, deleting boundary vertices when $d = N^{\Omega(1)}$ loses $\Omega(N)$ vertices, and single-axis faces $V_c^+, V_c^-$ preserve full symplectic rank (`rk_F7(U_+) = rk_F7(U_-) = rk_F7(U_0) = 4` on both `w6_b6_s4` and `w7_b7_s4`). |
| **4. VC-Dim + Matrix Rigidity $(P, m)$** | Thm 2.2: $\mathrm{minrk}_{\mathbb{F}_q}(G) \ge N_0 / (1+s_q^{q-1})$ and $\mathrm{VC}_{\text{closed}} \le b\log_2 3$. | **Coexistence barrier:** Low $\mathrm{VC} = O(\log N)$, low $\mathrm{minrk}_{\mathbb{F}_q}(\overline{G}) \le (\log N)^{q-1}$, and high $\mathrm{minrk}_{\mathbb{F}_q}(G) \ge N/(\log N)^{q-1}$ do not imply $\alpha \ge N^{1-o(1)}$ without exploiting $P_{xy}$'s restriction to subcube orthants (`w6_b6_s4` has $\mathrm{rank}_{\mathbb{F}_7}(P)=34$, $\mathrm{rank}_{\mathbb{F}_7}(J-A)=222$). |
| **5. Special case $P = J - A_G$ ($\omega_q = 0$ on all non-edges)** | $\mathrm{rank}_{\mathbb{F}_q}(A_G) \le 2 + s_q^{q-1} \implies \chi(G) \le q^{2 + s_q^{q-1}}$. | **Too weak at $s_q = \Theta(\log N)$:** $q^{O((\log N)^{q-1})} \gg N$, whereas Symplectic-Spread (Move 105 Thm 2.1) already gives $\chi(G) \le q^{s_q/2} + 1$. |

**Conclusion for (2a) (`conjecture` + `proved (written proof)` barrier):** `B56` in the strict non-expander interior $b \ge (1+\delta(\epsilon))\log_2 N$, $s_q \ge 2\epsilon \log_q N$ remains **open**. Any proof in the interior must bridge the **orthant–symplectic coupling barrier**: it must use the fact that $B$ comes from subcubes $\{H(x)\}$ **together with** $\omega_q(u(x), u(y)) \neq 0$ on $E(G)$, rather than passing through $\mathrm{sign\text{-}rank}(S)$, $\mathrm{rank}_{\mathbb{F}_q}(P)$, Cheeger cuts, or additive doubling.

---

## 3. Part (2b): Exponential-Amplification Attack on `wick` CPU ($b \in [6, 16], s \in \{4, 6, 8\}$)

### 3.1 Diagnosis of `w6_b6_s4` & Projective Clique Ceiling (`proved` + `computer-assisted`)

Inspecting `w6_b6_s4` (`223v`) and `w7_b7_s4` (`271v`) reveals **why** Move 105 reached $\chi_f \in \{32, 33\}$ at $b \le 7, s = 4$:
1. **Point reuse & exact SDP tightness on `w6_b6_s4`:** `w6_b6_s4` maps its `223` vertices onto only **`34` distinct projective points** in $\mathbb{P}(\mathbb{F}_7^4)$ (only `2/561` pairs orthogonal!), reusing each point up to `11` times across independent sets. Moreover, `SCS + exact eigvalsh(J + Y)` on `wick` certifies $\vartheta(\text{w6\_b6\_s4}) \le 14.0000000654 = \alpha(\text{w6\_b6\_s4})$, and $\omega(\text{w6\_b6\_s4}) = 33 = \chi_f(\text{w6\_b6\_s4})$ (max orthant clique `= 33`, `w7_b7_s4` has `39` distinct points and `18/741` orthogonal pairs).
2. **Projective Clique Dichotomy (`proved (written proof)`):** Let $\Gamma(\mathbb{P}(\mathbb{F}_q^{2r}))$ be the non-orthogonality graph on projective points ($\omega_q(u, v) \neq 0$). Any embedding $u : V \to K_C \subseteq \Gamma(\mathbb{P}(\mathbb{F}_q^{2r}))$ using a clique $K_C$ colors $G$ with $C$ colors (each fiber $u^{-1}(p)$ is independent), forcing:
   $$\frac{N}{\alpha(G)} \le \chi(G) \le C \le \omega\big(\Gamma(\mathbb{P}(\mathbb{F}_q^{2r}))\big) \le 1 + (2r)^{q-1} = \mathrm{poly}(s_q).$$
   Thus **clique-colored embeddings can never amplify $N/\alpha$ exponentially in $b + s_q$**! Empirically on `wick` (bit-sliced OpenMP clique search):
   - $\omega(\Gamma(\mathbb{P}(\mathbb{F}_7^4))) \ge 33$ ($\chi_{\text{cap}} = 50$),
   - $\omega(\Gamma(\mathbb{P}(\mathbb{F}_7^6))) \ge 56$ ($\chi_{\text{cap}} = 344$),
   - $\omega(\Gamma(\mathbb{P}(\mathbb{F}_7^8))) \ge 64$ ($\chi_{\text{cap}} = 2{,}402$),
   - $\omega(\Gamma(\mathbb{P}(\mathbb{F}_{49}^4))) \ge 373$ ($\chi_{\text{cap}} = 2{,}402$).
   Because $\Gamma(\mathbb{P}(\mathbb{F}_7^s))$ has edge density $6/7$, cliques stay near $O(\log_{7/6}(7^s)) = O(s)$ (`33 -> 56 -> 64`), whereas $\Gamma(\mathbb{P}(\mathbb{F}_{49}^4))$ has edge density $48/49$ (`>= 373`).

### 3.2 Closed-Form Middle-Layer Family $L(b, w)$ & Exact Clique-Cap Obstruction (`proved (written proof)`)

Let $L(b, w) := \{x \in \{-1, 0, +1\}^b : w(x) = w\}$ be the weight-$w$ layer of $P_3^{\boxtimes b}$.

**Theorem 3.1 (Exact Middle-Layer Independence Ratio & Exponential $s_q$ Blowup).**
1. *Exact invariants for all $1 \le w \le b$:* $|L(b, w)| = \binom{b}{w} 2^w$, $\alpha(P_3^{\boxtimes b}[L(b, w)]) = 2^w$, and
   $$\frac{|L(b, w)|}{\alpha(L(b, w))} = \binom{b}{w}.$$
   *Proof.* $\{+1, -1\}^w \times \{0\}^{b-w} \subseteq L(b, w)$ is an independent set of size $2^w$. Conversely, every $x \in L(b, w)$ belongs to $2^{b-w}$ orthants $\sigma \in \{-1, +1\}^b$; setting $y_\sigma := 2^{-(b-w)}$ on all $2^b$ orthant cliques $C(\sigma)$ gives $\sum_{\sigma \ni x} y_\sigma = 1$ for all $x \in L(b, w)$, proving $\alpha(L(b, w)) \le \overline{\chi}_f(L(b, w)) \le \sum_\sigma y_\sigma = 2^w$. $\square$
2. *Exponential $s_q$ blowup at $w = \lfloor b/2 \rfloor$:* Every orthant $C(\sigma)$ meets $L(b, \lfloor b/2 \rfloor)$ in a clique of size $\binom{b}{\lfloor b/2 \rfloor} = \Theta(2^b / \sqrt{b})$. By Move 105 Theorem 2.1 ($\omega \le 1 + s_q^{q-1}$),
   $$s_q\big(L(b, \lfloor b/2 \rfloor)\big) \ge 2^{\frac{b}{q-1}(1 - o(1))}$$
   (exponential in $b$). Moreover, any subset $V \subseteq L(b, w)$ satisfies $|V| = 2^{w-b}\sum_\sigma |V \cap C(\sigma)| \le 2^w (1 + s_q^{q-1})$.

### 3.3 `wick` CPU Scaling Sweep ($b \in [6, 16], s \in \{4, 6, 8\}$ over $\mathbb{F}_7$ and $\mathbb{F}_{49}$)

Using zero-matmul bit-sliced OpenMP C++ (`uint64_t` bitplanes + `__builtin_popcountll` + `uint8_t`, `<= 10` threads) + `OR-Tools CP-SAT` + `HiGHS` LP/MILP on `wick`, all curated `N > 500` witnesses and dual certificates are stored in [`data/track2_b56_interior.json`](../data/track2_b56_interior.json) and verified locally in [`checks/check_track2_b56_interior.py`](../checks/check_track2_b56_interior.py):

| Witness / Family | $q$ | $b$ | $s_q$ | $N$ | $\alpha$ | $N/\alpha$ | $\chi_f$ | $\frac{\ln(N/\alpha)}{b+s_q}$ | $\frac{\ln\chi_f}{b+s_q}$ | Status / Certificate |
|---|---|---|---|---|---|---|---|---|---|---|
| `w6_b6_s4` (`M105`) | $7$ | $6$ | $4$ | $223$ | $14$ | $15.93$ | $33.0$ | $0.2768$ | $0.3497$ | `exact` ($\vartheta \le 14.00000007$) |
| `w7_b7_s4` (`M105`) | $7$ | $7$ | $4$ | $271$ | $14$ | $19.36$ | $32.0$ | $0.2694$ | $0.3151$ | `exact` (`M105`) |
| `F7_6_b8_s6` | $7$ | $8$ | $6$ | $628$ | $21$ | $29.90$ | $60.0$ | $0.2427$ | $0.2925$ | `exact` ($\omega_{\text{orth}}=60=\chi$, MILP $\alpha=21$) |
| `F7_8_b8_s8` | $7$ | $8$ | $8$ | $807$ | $24$ | $33.63$ | $72.0$ | $0.2197$ | $0.2673$ | `exact` ($\omega_{\text{orth}}=72=\chi$, `CP-SAT` $\alpha=24$) |
| `F7_6_b10_s6` | $7$ | $10$ | $6$ | $730$ | $16$ | $45.63$ | $[55, 60]$ | $0.2388$ | $[0.2505, 0.2559]$ | `exact` $\alpha=16$ (`orthant_dual = 16.0`) |
| `F7_8_b10_s8` | $7$ | $10$ | $8$ | $936$ | $16$ | $58.50$ | $[70, 78]$ | $0.2261$ | $[0.2360, 0.2420]$ | `exact` $\alpha=16$ (`orthant_dual = 16.0`) |
| `F7_6_b12_s6` | $7$ | $12$ | $6$ | $802$ | $[20,25]$ | $[32.1, 40.1]$ | $[55, 60]$ | $\le 0.2051$ | $\le 0.2275$ | `CP-SAT` bracket |
| `F7_8_b12_s8` | $7$ | $12$ | $8$ | $1{,}050$ | $[24,30]$ | $[35.0, 43.8]$ | $[66, 76]$ | $\le 0.1889$ | $\le 0.2165$ | `CP-SAT` bracket |
| `F7_6_b14_s6` | $7$ | $14$ | $6$ | $1{,}090$ | $[28,45]$ | $[24.2, 38.9]$ | $[45, 60]$ | $\le 0.1831$ | $\le 0.2047$ | `CP-SAT` bracket |
| `F7_8_b14_s8` | $7$ | $14$ | $8$ | $1{,}327$ | $[29,49]$ | $[27.1, 45.8]$ | $[51, 72]$ | $\le 0.1738$ | $\le 0.1944$ | `CP-SAT` bracket |
| `F7_6_b16_s6` | $7$ | $16$ | $6$ | $1{,}466$ | $[34,77]$ | $[19.0, 43.1]$ | $[36, 60]$ | $\le 0.1711$ | $\le 0.1861$ | `CP-SAT` bracket |
| `F7_8_b16_s8` | $7$ | $16$ | $8$ | $1{,}763$ | $[39,88]$ | $[20.0, 45.2]$ | $[40, 72]$ | $\le 0.1588$ | $\le 0.1782$ | `CP-SAT` bracket |
| **`w6_k10_f49`** (`w6 x K_10`) | $49$ | $6$ | $4$ | $2{,}230$ | $14$ | $159.29$ | $330.0$ | $0.5071$ | $0.5799$ | `exact` ($340 \le 373$ clique + `w6` dual) |
| **`p3_8_l234_f49`** (`L(8,{2,3,4})`) | $49$ | $8$ | $4$ | $1{,}680$ | $16$ | $105.00$ | $[105, 256]$ | $0.3878$ | $\le 0.4621$ | `exact` $\alpha=16$ ($y_\sigma = 1/16$ + $256$-clq) |
| `F49_4_b8_s4` | $49$ | $8$ | $4$ | $3{,}200$ | $32$ | $100.00$ | $[182, 206]$ | $0.3838$ | $\le 0.4440$ | `exact` $\alpha=32$ (`orthant_dual = 32.0`) |
| `F49_4_b10_s4` | $49$ | $10$ | $4$ | $3{,}200$ | $16$ | $200.00$ | $[209, 310]$ | $0.3785$ | $\le 0.4098$ | `exact` $\alpha=16$ (`orthant_dual = 16.0`) |
| **`w6_sq_f49`** (`w6 x w6`) | $49$ | $12$ | $8$ | $49{,}729$ | $196$ | $253.72$ | $1{,}089.0$ | $0.2768$ | $0.3497$ | `exact` ($\alpha = \vartheta^2 = 196$, $\chi_f = 33^2$) |

**Key Conclusions for (2b) (`computer-assisted (exact arithmetic)` + `proved (written proof)`):**
1. **Subexponential decay over $\mathbb{F}_7$ (`b+s = 10 -> 24`):** Across all C++ constructions (random point search, blowups `w6 + b_extra`, cloning `w6 x K_k`, and clique-seeded reuse-first embeddings), $\frac{\ln(N/\alpha)}{b+s}$ drops monotonically over $\mathbb{F}_7$: `0.2768 (b=6,s=4) -> 0.2694 (7,4) -> 0.2427 (8,6) -> 0.2388 (10,6) -> 0.2261 (10,8) -> <= 0.2051 (12,6) -> <= 0.1889 (12,8) -> <= 0.1738 (14,8) -> <= 0.1588 (16,8)`, and $\chi_f$ hits the projective clique ceiling (`<= 60` at $s=6$, `<= 78` at $s=8$).
2. **$\mathbb{F}_{49}$ quadratic product (`w6_sq_f49`) & non-iterability:** Using $\mathbb{F}_{49} = \mathbb{F}_7[i]$ ($\dim_{\mathbb{F}_7} \mathbb{F}_{49} = 2$), $\widetilde{M} = M^{(1)} \oplus i M^{(2)}$ embeds the **unthinned** strong product $G_1 \boxtimes G_2$ with $b \le b_1 + b_2$ and $s_{\mathbb{F}_{49}} \le s_{\mathbb{F}_7}(G_1) + s_{\mathbb{F}_7}(G_2)$ (zero cancellation). Applied to `w6_b6_s4 \boxtimes w6_b6_s4`, `w6_sq_f49` achieves exact $\alpha = \vartheta^2 = 196$ and $\chi_f = 33^2 = 1{,}089$ at $N = 49{,}729$, preserving `0.2768` at $k = 2$. However, it **cannot** iterate to $k \ge 3$ over fixed $\mathbb{F}_{49}$ ($\dim_{\mathbb{F}_7} \mathbb{F}_{49} = 2$; at $k \ge 6$, $\omega(G_1^{\boxtimes 6}) = 33^6 > 1 + 24^6$), and cloning `w6_k10_f49` hits the $s_{49} = 4$ ceiling (`<= 2402`, decaying `0.5071 -> 0.3878 -> 0.3785 -> <= 0.2708` as $b = 6 \to 8 \to 10 \to 12$).
3. **Zero native $Q_H^n$ rate-$t$ impact:** Every Subcube-Helly witness satisfies $|V|^{1/b} \le 3 < \sqrt{21} < t = \vartheta_7^3/7 \approx 5.2167554$ (even `w6_k10_f49` has $2{,}230^{1/6} = 3.614 < t$, and generic $Q_H^m$ length $m \le b + 216 s_{49} = 870$ gives $N^{1/m} = 1.0089 \ll t$).

---

## 4. Constructive Adaptation Analysis & Move 107 Prototypes

Stopping at a plateau or barrier leaves open whether the ceiling is **intrinsic to `B56`** or an **artifact of how current proofs and finite searches decouple the subcube and symplectic coordinates**. Here we pinpoint the exact unused degrees of freedom on both sides and define concrete Move 107 prototypes.

### 4.1 Exact Unused Degrees of Freedom Behind the Move 106 Stalls

1. **Proof Side ($P_{xy}$ non-edge freedom & sparse-graph Forster blindness):**
   - In Move 106 §2.2–2.3, $P_{xy} = 1 - \omega_q(u(x), u(y))^{q-1}$ vanishes on $E(G)$ and equals $1$ on $\Delta$, but is **completely unconstrained on $E(\overline{G})$** (`95.1%` nonzero $\omega_7$ on `w6_b6_s4` non-edges; $\mathrm{rank}_{\mathbb{F}_7}(P) = 34 \ll \mathrm{rank}_{\mathbb{F}_7}(J - A) = 222$). Any linear-algebraic rank bound on $P$ (or Hadamard product $P \circ Q = I$) treats $95\%$ of non-edges identically to edges!
   - Simultaneously, $S = A_{\overline{G}} - A_G - I$ has $\|S\|_2 = \Theta(N)$ whenever $\bar{d}_G \le (1/2 - c)N$ ($N/\|S\|_2 \le 3.38$ across all controls), making global Forster/discrepancy bounds blind to sparse or clustered edge sets.
2. **Construction Side (Clique-coloring bottleneck, middle-layer clique blowup, and $\mathbb{F}_{49}$ $k=2$ wall):**
   - **Clique-colored embeddings (`w6_b6_s4`, `F7_6_b8_s6`, `F7_8_b10_s8`):** Mapping color classes to a clique $K_C \subseteq \Gamma(\mathbb{P}(\mathbb{F}_q^{2r}))$ forces $\chi(G) \le C \le 1 + (2r)^{q-1} = \mathrm{poly}(s_q)$ (`33 -> 56 -> 64` over $\mathbb{F}_7$), precluding exponential amplification in $b + s_q$.
   - **Middle-layer subcubes $L(b, w)$:** Achieving $N/\alpha = \binom{b}{\lfloor b/2\rfloor} = \Theta(2^b/\sqrt{b})$ forces orthant cliques of size $\binom{b}{\lfloor b/2\rfloor}$, blowing up $s_q \ge 2^{b/(q-1)(1-o(1))}$.
   - **$\mathbb{F}_{49}$ complexified products:** $\widetilde{M} = M^{(1)} \oplus i M^{(2)}$ preserves $\frac{\ln(N/\alpha)}{b+s_{49}} = 0.2768$ at $k=2$ (`w6_sq_f49`, $N = 49{,}729$), but halts at $k = 2$ because $\dim_{\mathbb{F}_7}\mathbb{F}_{49} = 2$.

### 4.2 Concrete Adaptation & Hybridization Paths

#### A. Adapting the Construction Side (Bypassing Clique Coloring & $k=2$)
1. **Growing Extension Fields $\mathbb{F}_{7^k}$ ($k \to \infty$) vs. Fixed-$q$ Cost (`proved (written proof)` trade-off):**
   Using an $\mathbb{F}_7$-basis $1, \alpha, \dots, \alpha^{k-1}$ of $\mathbb{F}_{7^k}$, the linear combination $\widetilde{M}(x, y) := \sum_{j=0}^{k-1} \alpha^j M^{(1)}_{x_j, y_j}$ embeds the full unthinned strong power $G_1^{\boxtimes k}$ (`w6_b6_s4^{\boxtimes k}`) with $b \le 6k$ and $s_{\mathbb{F}_{7^k}} \le 4k$, preserving $\frac{\ln(N/\alpha)}{b + s_{\mathbb{F}_{7^k}}} \ge 0.2768$ for all $k \ge 1$ (since $\alpha(G_1^{\boxtimes k}) \le \vartheta(G_1)^k \le 14.00000007^k$). However, reducing $\mathbb{F}_{7^k}$ back to fixed $\mathbb{F}_7$ costs $k$ simultaneous $\mathbb{F}_7$-checks (matching `EXTRACTION.md`'s multi-check Product Lemma $2^k \le 7^r$, i.e. $r = \Theta(k)$ checks), and the $\mathbb{F}_{7^k}$ clique cap $1 + (4k)^{7^k - 1}$ grows doubly exponentially in $k$. Thus growing-$q$ preserves rate only in the **growing-check** ($r = \Theta(\log N)$) regime, **not** fixed-field `B56`.
2. **Non-Clique-Colored, Subcube–Symplectic Co-Design (`conjecture`):**
   To break the $\chi \le 1 + (2r)^{q-1}$ polynomial ceiling over **fixed** $\mathbb{F}_7$ or $\mathbb{F}_{49}$, $u(V)$ must deliberately include $\Omega(N^2 / \mathrm{poly}(s_q))$ **orthogonal pairs** ($\omega_q(u(x), u(y)) = 0$, as in $\Gamma(\mathbb{P}(\mathbb{F}_q^{2r}))$ itself where $\chi = q^r + 1$), and $t(x) \in \{-1, 0, +1\}^b$ must be co-designed specifically to separate those orthogonal pairs with $b = O(\log N)$ bicliques (rather than taking generic weight layers $L(b, w)$ first and clique-coloring afterward).
3. **Cancellation-Thinned & Vertex-Gauged Powers $S_k \subseteq (\text{w6\_b6\_s4})^k$ (`conjecture`):**
   In $G_1^{\boxtimes k}$, $b \le 6k$ holds automatically; only edge cancellation $\sum_{j=1}^k \lambda_j(x)\lambda_j(y) \omega_0(u_0(x_j), u_0(y_j)) \equiv 0 \pmod 7$ (on $\sim 1/7$ of multi-coordinate edges) and $\omega(G_1^{\boxtimes k}) = 33^k > 1 + (4k)^6$ ($k \ge 6$) blocked fixed-$\mathbb{F}_7$ embedding. Thinning $S_k \subseteq V_1^k$ to forbid cancellation patterns (or choosing vertex-dependent scalar gauges $\lambda(x) \in (\mathbb{F}_7^*)^k$) directly targets $k \ge 3$ over fixed $\mathbb{F}_7$.
4. **Native Unpinned $Q_H^n$ Two-Check Coupling (`conjecture`):**
   Move 105 Track 3's `525`-vertex $Q_H^8$ witness escaped pinned-$h$ via unpinned $V_x \subseteq (\mathbb{F}_7^n)^*$; lifting that unpinned $V_x$ geometry directly inside $Q_H^n$ avoids the $b + 54s$ generic encoding bottleneck ($2 < \sqrt{21} < t$).

#### B. Adapting the Proof Side (Bridging the $95\%$ Non-Edge Freedom of $P$)
1. **Fixed-Weight Shell Localization of $P \circ (BB^\top)$ (`proved` setup + `conjecture` lift):**
   On any `B56` graph, Pigeonhole extracts a narrow weight shell $V_w = \{x \in V_0 : w(x) = w\}$ of size $\ge N_0 / (b+1)$ where $B_w B_w^\top$ has constant diagonal $2^{b-w}$ and $K_w := 2^{-(b-w)} B_w B_w^\top \succeq 0$ over $\mathbb{R}$ (with $\alpha(G[V_w]) \le \overline{\chi}_f \le 2^w$). Adapting Theorem 2.2 from the full $2^b$-dimensional space to the **localized shell matrix** $B_w$ — and using $1 - P_{xy} = \omega_q(u(x), u(y))^{q-1}$ together with biclique-multiplicity weights $(1 + z)^{m(x,y)}$ on $V_w$ — restricts the non-edge freedom to pairs already surviving $H(x) \cap H(y) = \emptyset$.
2. **Cheeger / Coordinate Splitting with Clique-Coloring Stopping Rule (`conjecture`):**
   Recursive bisection on $V_c^+, V_c^-, V_c^0$ stalled in Move 105 because $|V_c^0| \approx \frac{\delta}{1+\delta}N$ forced $2\times$ duplication. Adapting the recursion to **halt immediately** on any subset $U$ whose projective image $u(U)$ satisfies $\chi(\Gamma[u(U)]) \le 1 + s_q^{q-1}$ (which already guarantees $\alpha(G[U]) \ge |U| / (1 + s_q^{q-1})$!) forces every remaining open branch to maintain **strictly non-clique symplectic structure** ($\chi \gg 1 + s_q^{q-1}$, hence dense $\omega_q = 0$ non-edges), enabling joint tracking of $(b, s_q)$ and weight concentration $\overline{w}$.

### 4.3 Concrete Move 107 Testable Prototypes

| Prototype ID | Target Side | Exact Testable Construction / Lemma (`conjecture`) | Decisive Falsification / Success Gate |
|---|---|---|---|
| **M107-1** | Construction (`wick` C++/SAT) | **Gauged & Thinned Powers $S_k \subseteq (\text{w6\_b6\_s4})^k$:** Optimize vertex gauges $\lambda : V_1^k \to (\mathbb{F}_7^*)^k$ and maximal zero-cancellation subsets $S_k \subseteq V_1^k$ ($k=2,3$) at $b=6k, s_7=4k$ (or $4k+2$). | Success iff $\frac{\ln(|S_k|/\alpha)}{b+s_7}$ beats Move 106's decaying curve (`0.2768 -> 0.2427 -> 0.2388`) at $b \ge 12$. |
| **M107-2** | Construction (`wick` C++/SAT) | **Reverse Projective-to-Subcube Co-Design in $\mathbb{P}(\mathbb{F}_7^6)$:** Start from non-clique subsets $U_0 \subseteq \mathbb{P}(\mathbb{F}_7^6)$ with $|U_0| \in [120, 344]$ and high $\chi(\Gamma[U_0]) > 100$ (e.g., $\mathbb{P}(\mathbb{F}_7^6)$ subspreads), then minimize the biclique cover $b(\Gamma[U_0]^c)$ (or blowups) via `CP-SAT` / bit-sliced C++. | Success iff $b \le 12$ achieves $\chi_f > 80$ and $N/\alpha > 60$ with **non-clique** $U_0$ ($\chi > \omega_{\text{proj}}$). |
| **M107-3** | Proof (`S4`) | **Shell-Localized Rigidity & Non-Clique Bisection:** Measure $\mathrm{minrk}_{\mathbb{F}_7}(G[V_w])$ and $\mathrm{rank}_{\mathbb{F}_7}(B_w B_w^\top)$ on single-weight shells $V_w$ of `w6_b6_s4`, `w7_b7_s4`, `F7_6_b8_s6`, and test whether forcing $\chi(\Gamma[u(U)]) > 1 + s_q^{q-1}$ drops the non-zero coordinate slack $\delta$ in recursive bisection. | Success iff shell rank or non-clique branching factor yields a strict improvement over Move 105 Theorem 2.3's $\delta(\epsilon)$ boundary. |
| **M107-4** | `S4` Bridge (`Q_H^n`) | **Unpinned $Q_H^n$ Nonlinear Two-Check Search:** Search $Q_H^8$ and $Q_H^{10}$ for unpinned 2-check supports ($r_x \le 2$, spanning $\mathbb{P}^{n-1}(\mathbb{F}_7)$) maximizing $|S_n| / \alpha(G_Q[S_n])$ beyond Move 105's $525/15 = 35$ (`S_{unpin}`). | Success iff $|S_n| / \alpha$ grows faster than $(525/15)^{n/8}$ toward $t^n / \Theta(Q_H)^n$. |

---

## 5. Calibration & Standalone Verification (`checks/check_track2_b56_interior.py`)

Runs cleanly on local macOS under single-threaded `python3 -B -W error` (with **zero** `ortools` or `sympy` imports and `N <= 500` dense `float64` matrix cap), verifying:
- Calibration Quartet (`calibration_suite.run_selftest()`, `W32.3`, `C_5^4` KF `25`, `G_27` `rank(I-G_27) = 7`, `H_8`, `P_6 = 3`);
- Proof-side theorems (2a) & (2b): $C_5^{\boxtimes m}[S]$ ($m = 4, 5, 6$), $P \circ (BB^\top) = \mathrm{diag}(2^{b-w(x)})$ on `w6_b6_s4` & `w7_b7_s4`, exact non-edge $\omega_7 \neq 0$ counts & $\mathrm{rank}_{\mathbb{F}_7}(P)$ vs $\mathrm{rank}_{\mathbb{F}_7}(J - A)$, Forster $\|S\|_2$ bounds on all 5 controls (`w6_b6_s4`, `w7_b7_s4`, `C_5^2`, `G_27`, `ER_7`), and Theorem 3.1 exact $L(b, w)$ identities ($b = 4, 6, 8$);
- All curated `N > 500` witnesses in `data/track2_b56_interior.json` via sparse subcube / $\mathbb{F}_7$ / $\mathbb{F}_{49}$ edge verification and compact dual certificates (`w6_b6_s4` `eigvalsh(J + Y) <= 14.00000007` on `223v <= 500`, sparse orthant-MILP / orthant-LP dual `16.0` on `F7_6_b8_s6` / `F7_6_b10_s6` / `F7_8_b10_s8`, `w6_k10_f49` `2230v`, `p3_8_l234_f49` `1680v`, `w6_sq_f49` `49,729v`) plus native $Q_H^n$ rate ceilings.
