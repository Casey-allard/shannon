# Chair T3 Memo — Constructive Combinatorics & Equality Rigidity for the FLT / Frey-Object Architecture

_Convocation 10 · Chair T3 (Constructive Combinatorics & Equality Theorist) · 2026-12-24 · Anchor: `origin/main` `95aa81a9f` (post-Move 40)_

> **Executive Summary:**
> 1. **Branch B (new exact theorems & bottleneck diagnosis):** We diagnose why single-copy pinch graphs $H_k \le C_7$ (`B43`) cannot by themselves contradict a Frey point $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_7) < \vartheta(C_7)$, **correct a subtle `W32.3` hypothesis** ($\Phi(C_5)=\sqrt{5}$ is *not* automatic for general $\Phi \in \Delta(\mathcal{G})$), prove the exact complement collapse **$\Phi(\overline{H}_8) = \Phi(\overline{H}_9) = 3$** identically on $\Delta(\mathcal{G})$, prove **`Thm T3-1-NoGo`** killing $\vartheta'(C_q^{\boxtimes qm}[T_{U_q}])$ asymptotically (explaining `C_5^5[(1^5)]`'s `3.33%` shift gap), and discover the **exact 32-regular quotient supergraph $Q_H^+ \cong (C_7 * C_7 * C_7)[H^\perp]$** (`|S|=32`, `|S^c|=16`, $\alpha(Q_H^+)=4$, $\vartheta(Q_H^+)=\vartheta'(Q_H^+)=\vartheta(C_7)^3/7$ with exact factorization $X'(Q_H)(a,b) = 7 X_0(a) X_0(2b) X_0(2a+b)$ and $\overline{Q_H^+} = (\overline{C}_7^{\boxtimes 3})[H^\perp]$).
> 2. **Branch A (lethal non-crystal / keyed-flat stress-test):** Using **three explicitly verified optimal `C_5` counter-models** (`C_5^4` `KF`, `C_5^4` `KF_chiral` with `0` translation periods, and `C_5^6` **triangular keyed-flat `I_3(f)`**), we prove that **every** Branch A claim relying on fixed-$k$ shift-stationary cylinder entropy $H(\mu_\infty^{(k)})/k \to \ln\vartheta$, conditional entropy $h_k \le \ln\vartheta$, periodicity, linear subgroups, or local Fourier peaks is **false already for `C_5`**. By contrast, **full-$n$** `p_hat|_{B_0^{(n)}\setminus\{0\}} = 0`, **full-$n$** `||p_n||_2^2 <= 7^{-2n/3}` (even after $n$-shift Cesàro averaging, up to a factor of $n$), `RLT-3 + off_0=0`, and `Track M` $E_{d,k}=0$ **survive** arbitrary keyed-flat / `C23`-style row-dependent substitutions.
> 3. **Moves 41–43:** Three strictly **zero-matmul** (`uint8 Z/256Z` bitshifts/XOR/popcount/ternary LUTs/Rader-7 butterflies) falsifiable kill-tests, zero finite-power trophy hunting.

---

## 0. Prior-Art Audit & Broken Assumptions (Mandatory Gate)

Queries executed via `scripts/atlas_query.py --open-seams` and `--search` (`Vrana`, `homomorphism`, `blowup`, `Q_H`, `Schrijver`, `keyed`, `substitution`, `Haemers`, `positive-map`, `H_8`, `H_9`) and `scripts/archive_search.py` (`co-homomorphism rigidity Vrana Frey spectrum`). Every proposal breaks a stated closed-bucket assumption:

| Proposal | Closed bucket(s) referenced | Hidden assumption broken |
| :--- | :--- | :--- |
| **`T3-0` (Frey Pinning + `W32.3` Correction + $\overline{H}_9$ Collapse)** | **B37** (poset non-pinning), **B43** ($H_8 \le C_7$) | Separates unconditional $\Phi \in \Delta(\mathcal{G})$ bounds ($\Phi(\overline{C}_7) \le 7/3$) from the `C_5`-tight stratum $\Delta_{C_5}(\mathcal{G})$ ($\Phi(\overline{C}_7) \le \sqrt{5}$), and adds exact complement/quotient equalities $\Phi(\overline{H}_8)=\Phi(\overline{H}_9)=3$ and $\overline{K}_7 \boxtimes Q_H \le C_7^3$. |
| **`T3-1` (`Thm T3-1-NoGo` on `Cay(S_q)` + $Q_H^+$ Exact Hyperplane Supergraph)** | **B43** (finite $H_8$ pinch), **B48** ($Q_H$ `H3` upper-bound kill), **B38/B39** (single-graph conic/positive-map factorizations) | Shows why uniform-type $\vartheta'(C_q^{qm}[T_{U_q}])$ cannot stay below $\vartheta(C_q)$ asymptotically (`X_0 \ge 0` local-CLT floor), and replaces $Q_H$ with the strictly denser, exact-factorizing $Q_H^+ \le Q_H$ (`16` non-edges vs `22`, $\overline{Q_H^+} = (\overline{C}_7^{\boxtimes 3})[H^\perp]$) whose optimal $X'(Q_H)$ has `6` exact zeros on $S_{Q_H}^c$. |
| **`T3-2` (`odd-F_1` Quotient-Lift vs `T1-1*` No-Go & Non-$\vartheta$ `B16+B38+B39` Testbed)** | **B16** (submodular rank $\ge 3.5$), **B38/B39** (PSD/positive-map cones), **B43** ($H_8 \le C_7$), **Move 37** (`Thm T1-1*-NoGo`) | Tests whether `H_9`'s strictly negative unique $X_0(1,4)=-0.017122$ (`F_1 \neq \emptyset`, escaping `Thm T3-1-NoGo`) makes `odd-F_1`-only converge strictly below $\vartheta(H_9)$ as $k \to \infty$ (where single-graph `Thm T1-1*` collapses at $O(1/k)$), and pairs with `Q_H^+` to probe non-$\vartheta$ separation inside `C_7`'s hyperplane. |
| **`T3-3` (`Thm T3-STRESS`: Non-Crystal / Keyed-Flat Kill of Fixed-$k$ Branch A)** | **B20–B22, B25–B26, B41–B42, B45** ($u_1$-face finite relaxations), **B51** (`IDel` collapse), **Move 25A/26B** ($\mathcal{P}_k^{\mathrm{stat}}$) | Breaks the unstated assumption that a sequence $I_n$ achieving $\Theta(C_7)=\vartheta(C_7)$ induces a low-entropy or correlated shift-stationary limit $\mu_\infty \in \mathcal{P}_\infty^{\mathrm{stat}}$ — explicitly disproved on `C_5` by `KF_chiral` and triangular `I_m(f)`. |

---

## 1. Branch B — Co-Homomorphism, Blowup & Sandwich Rigidity Against Frey Point $\Phi \in \Delta(\mathcal{G})$

### 1.1 Lemma `T3-0`: Exact Frey Pinning Package (Verified by Exact Backtracking & Zero-Matmul HiGHS LP)

Assume $\Theta(C_7) < \vartheta(C_7)$. By Strassen–Vrana duality, there exists a universal asymptotic-spectrum point $\Phi \in \Delta(\mathcal{G})$ satisfying (P1) $\Phi(G \sqcup H) = \Phi(G)+\Phi(H)$, (P2) $\Phi(G \boxtimes H) = \Phi(G)\Phi(H)$, (P3) $G \le H \iff \mathrm{hom}(\overline{G} \to \overline{H}) \implies \Phi(G) \le \Phi(H)$, (P4) $\Phi(\overline{K}_m) = m$, and $\Phi(C_7) < \vartheta(C_7) = 3.3176672074$.

All co-homomorphisms below were **re-verified exactly** against `move26_graphs.json` and $Q_H = C_7^3 / \langle(1,2,3)\rangle$ (`N = 49`, `|S_{Q_H}| = 26`, `|S_{Q_H}^c| = 22`):

1. **Corridor & `W32.3` Subtlety Correction (Honest Audit):**
   - Since $\overline{K}_7 \le C_7 \boxtimes \overline{C}_7$, **every** $\Phi \in \Delta(\mathcal{G})$ obeys $\Phi(C_7)\Phi(\overline{C}_7) \ge 7$, so
     $$\Phi(C_7) \in \big[3.2588407547,\; 3.3176672074\big), \qquad \Phi(\overline{C}_7) \ge \frac{7}{\Phi(C_7)} \in \big(2.1099162642,\; 2.14800310\big].$$
   - **Critical caveat:** $\overline{C}_7 \le C_5$ (`0→0, 1→2, 2→0, 3→2, 4→4, 5→1, 6→3`) implies $\Phi(\overline{C}_7) \le \Phi(C_5)$. **However**, an arbitrary $\Phi \in \Delta(\mathcal{G})$ is **not** forced to satisfy $\Phi(C_5) = \sqrt{5}$: e.g., fractional clique cover $\overline{\chi}_f \in \Delta(\mathcal{G})$ gives $\overline{\chi}_f(C_5) = 5/2 = 2.5$ and $\overline{\chi}_f(\overline{C}_7) = \chi_f(C_7) = 7/3 = 2.333333 > \sqrt{5}$. Thus **`W32.3` ($\Phi(\overline{C}_7) \in (2.109916, \sqrt{5}]$) pins the `C_5`-tight stratum $\Delta_{C_5}(\mathcal{G}) := \{\Phi \in \Delta(\mathcal{G}) : \Phi(C_5) = \sqrt{5}\}$**; unconditionally, only $\Phi(\overline{C}_7) \le 7/3$ holds (and similarly Haemers $\mathcal{H}_{\mathbb{F}_2}$ gives $\mathcal{H}_{\mathbb{F}_2}(G_{27})=7 < 9$ while violating $\vartheta$ upward on $\overline{G}_{27}$: $\ge 27/7 = 3.857 > 3 = \vartheta(\overline{G}_{27})$).

2. **Exact Pinch DAG & New Complement Collapse:**
   - Re-verified primal co-homomorphism chains (with explicit fibers into $C_7$):
     $$\overline{C}_7 \le H_8 \le P_{37,12} \le H_9 \le H_{12b} \le H_{12} \le C_7, \qquad \overline{C}_7 \le P_{29,12} \le H_9.$$
     Exact invariants: `H_8 (8v, 12e, α=3, ω=3)`, `H_9 (9v, 16e, α=3, ω=3)`, `P29_12 (12v, 36e, α=3, ω=4)`, `P37_12 (12v, 38e, α=3, ω=4)`, `H_12b (12v, 37e, α=3, ω=5)`, `H_12 (12v, 35e, α=3, ω=5)`.
   - **Exact complement collapse (newly verified by backtracking):**
     - `H_9_bar <= H_8_bar <= Kbar_3` (`H_8_bar -> Kbar_3`: `[2,0,1,2,1,0,1,0]`; `H_9_bar -> Kbar_3`: `[0,1,2,0,1,2,0,1,2]`), and `Kbar_3 <= H_9_bar` (`ω(H_9) = 3`).
     - Therefore:
       $$\overline{K}_3 \le \overline{H}_9 \le \overline{H}_8 \le \overline{K}_3 \implies \mathbf{\Phi(\overline{H}_8) = \Phi(\overline{H}_9) = 3 \quad \forall\,\Phi \in \Delta(\mathcal{G})!}$$
     - Also verified: `H_8_bar <= C_7`, `H_9_bar <= C_7`, `C_5 <= H_8_bar, H_9_bar, H_12_bar` (`[0,0,1,1,2]`), while `H_12_bar </= Kbar_3, H_9_bar, C_7` (`ω(H_12) = 5 > 3`).
     - Note triviality check: `C_7, H_8, H_9 <= G_27` all hold trivially via clique cover $\overline{\chi}(G) = 4 \le 6 = \alpha(G_{27})$; exact backtracking proved `C_7 </= G_27bar`.

3. **Exact `Q_H` Factoring & One-Way Tightening:**
   - Because $H = \langle(1,2,3)\rangle$ is an independent set of size `7` in $C_7^{\boxtimes 3}$, the coset bijection $(t, (0,a,b)) \mapsto (0,a,b) + t(1,2,3)$ yields the exact co-homomorphism **$\overline{K}_7 \boxtimes Q_H \le C_7^{\boxtimes 3}$** (and also the trivial $t=0$ slice gives $Q_H \le C_7^{\boxtimes 2}$, plus $C_7 \le Q_H$ via $8$ cyclic maps e.g. $i \mapsto (0,i)$, $\overline{C}_7 \le Q_H$, $C_5 \le Q_H$, $H_9 \le Q_H$, and $C_7 \le \overline{Q}_H$).
   - Since $7 \cdot \vartheta(Q_H) = \vartheta(C_7)^3$ exactly, Branch B forces:
     $$\Phi(Q_H) \le \frac{\Phi(C_7)^3}{7} < \vartheta(Q_H) = 5.2167547527, \qquad \Phi(\overline{Q}_H) \ge \frac{49}{\Phi(Q_H)} \ge \frac{343}{\Phi(C_7)^3} > \vartheta(\overline{Q}_H) = 9.3928126436.$$
   - Unconditional ceiling: $\Phi(\overline{Q}_H) \le \chi_f(Q_H) = 49/4 = 12.25$ (with $\alpha(Q_H)=4, \omega(Q_H)=8, \alpha(Q_H^2)=21 \implies \Phi(Q_H) \ge \sqrt{21}=4.5826$; note $3.25884^3/7 = 4.94415$, so `Q_H` is pinned from *above* by `C_7` unless $\Theta(Q_H) > 4.94415$!).
   - Move 40B product witnesses (`C_7^2 ⊠ Q_H >= 48`, lift `336` in $C_7^5$; `C_7^3 ⊠ Q_H >= 145`, lift `1,015` in $C_7^6$) obey $\Phi(C_7)^r \Phi(Q_H) \ge 48, 145$ — compatible with $\Phi(C_7) \ge 3.25884, \Phi(Q_H) \ge 4.5826$.

4. **Track W Pentagon Sandwich (`Step 19 Thm D2`):**
   - $P^* := C_5[359, 19, 8, 8, 348] \le H_6[w] \le C_7^{\boxtimes 5}$ with $\vartheta_w(P^*) = 367.58856$ ($\vartheta_w(P^*)^{1/5} = 3.2589102 > \mathrm{C23}$).
   - Pinning effect: **if** $\Phi(C_7) < 3.2589102$, then $\Phi(C_5[P^*]) < \vartheta_w(P^*)$, forcing $\Phi$ to be a strict non-Marton spectral point on weighted $C_5$. For $\Phi(C_7) \in [3.2589102, 3.3176672)$, `P*` is silent.

5. **Exact Bottleneck Diagnosis (`Why finite H_k <= C_7 cannot kill Phi`):**
   - Because $H \le C_7$ yields only the **lower bound** $\Phi(C_7) \ge \Phi(H)$, and $\vartheta'(H_9) = 3.308519 < \vartheta(C_7)$ while $\alpha(H_9^{1..3}) = \alpha(C_7^{1..3}) = (3, 10, 33)$, **no** inequality on `H_9` alone can contradict $\Phi(C_7) < \vartheta(C_7)$. Nor can any $H^* \ge C_7^{\boxtimes r}$ beat $\vartheta(C_7)^r$ via $\vartheta'$ (since $\vartheta'$ is monotone under $\le$, so $\vartheta'(H^*) \ge \vartheta'(C_7^{\boxtimes r}) = \vartheta(C_7)^r$).
   - **To contradict $\Phi(C_7) < \vartheta(C_7)$ via co-homomorphisms, we need one of two things:**
     - *(Lower squeeze)* A graph $U \le C_7^{\boxtimes r}$ whose **proved** $\Theta(U)^{1/r}$ exceeds $\Phi(C_7)$ (e.g., $\Theta(U)^{1/r} \to \vartheta(C_7)$, such as $Q_H$, $Q_H^+$, or a higher-weight $G[w] \le C_7^{\boxtimes r}$); **or**
     - *(Complement / non-$\vartheta$ ceiling)* A graph $W$ with $\overline{C}_7^{\boxtimes k} \le W$ (or $\overline{Q_H^+} \le W$) and an upper bound $\Phi(W)^{1/k} < 7 / \Theta_{\mathrm{lb}}(C_7) = 2.148003$ — or a **genuinely non-$\vartheta$ global $\Phi$** escaping `B16+B38+B39`!

---

### 1.2 Theorem `T3-1` — Exact `Q_H^+` Hyperplane Supergraph (New Discovery!) & `Thm T3-1-NoGo` on `Cay(S_q)` Shifts

#### Part A: `Thm T3-1-NoGo` (Why `Cay(S_q)` Cyclic-Shift Schrijver Gaps Vanish Asymptotically)

**Theorem (`T3-1-NoGo`, proved):** For any odd cycle $C_q$ ($q \ge 5$), let $T_m := C_q^{\boxtimes qm}[T_{U_q}]$ be the induced subgraph on the exact uniform type class $T_{U_q} = \{x \in \mathbb{Z}_q^{qm} : \forall a \in \mathbb{Z}_q,\; \#\{i : x_i = a\} = m\}$.
1. **Exact capacity equality:** By taking $I \times \sigma(I) \times \cdots \times \sigma^{q-1}(I) \subseteq C_q^{\boxtimes qn}$ (for cyclic shift $\sigma: x \mapsto x+1 \bmod q$) and pigeonholing over the $\le (qn+1)^q$ types (around the exact mean type $U_q$),
   $$\Theta(C_q) = \lim_{m \to \infty} \alpha(T_m)^{1/(qm)}.$$
2. **Asymptotic collapse of $\vartheta'(T_m)$:** Because $C_q$'s optimal primal Lovász matrix $X_0$ is **entrywise nonnegative** ($X_0 \ge 0$, circulant, $\mathrm{diag}(X_0) = 1/q$, $\sum X_0 = \vartheta(C_q)$), the normalized principal submatrix $M_T := X_0^{\otimes qm}|_{T_{U_q}} / \mathrm{tr}(X_0^{\otimes qm}|_{T_{U_q}})$ is **primal-feasible for Schrijver's $\vartheta'(T_m)$** ($M_T \succeq 0, M_T \ge 0, M_T[E]=0, \mathrm{tr}=1$). Writing $\tilde P(d) = q X_0[0,d] / \vartheta(C_q)$ (a symmetric probability law on $\mathbb{Z}_q$), for any fixed $x \in T_{U_q}$ the empirical symbol counts of $y = x + d$ ($d \sim \tilde P^{\otimes qm}$) are a sum of $q$ multinomials with exact mean $(m,\dots,m)$, so by the local CLT on $\mathbb{Z}^{q-1}$,
   $$\vartheta'(T_m) \ge \frac{\mathbf{1}^\top M_T \mathbf{1}}{1} = \vartheta(C_q)^{qm} \cdot \mathbb{P}[x + d \in T_{U_q}] = \vartheta(C_q)^{qm} \cdot \Theta\!\big(m^{-(q-1)/2}\big).$$
   Therefore **$\lim_{m \to \infty} \vartheta'(T_m)^{1/(qm)} = \vartheta(C_q)$** unconditionally!

- **Numerical sanity check (pure scalar, zero matmul):**
  - At $m = 1$ on `C_5^5[(1^5)]`: `prob_perm = 0.068328`, `M_T = 3.819660 <= 29.004897 = vt'(C_5^5[(1^5)])` (Move 39A).
  - At $m = 1$ on `C_7^7[(1^7)]`: `prob_perm = 0.009122`, `M_T = 40.355334 <= 630.0` (Move 40C).
- **Consequence:** Although cyclic shifts drive `100%` of the finite `3.33%` Schrijver gap at $m=1$ on `C_5^5[(1^5)]` (and remain open for finite $m=1$ on `C_7^7[(1^7)]`), `vt'(C_q^{qm}[T_{U_q}])` **cannot** beat $\vartheta(C_q)$ asymptotically (explaining why `C_5` is never contradicted!). Only an invariant that either breaks $X_0 \ge 0$ (like **`H_9`**) or replaces $\vartheta'$ with a non-PSD functional (like **`B49`** tracial `alpha_qc` — recall Move 38B got `alpha_qc(C_5^5[(1^5)]) <= 29 < 30`) can survive asymptotically.

#### Part B: Discovery of the Exact 32-Regular Supergraph `Q_H^+` Inside `C_7^3`'s $\vartheta$-Hyperplane

Because $Q_H$ is an abelian Cayley graph on $\mathbb{Z}_7^2$, **both its Lovász $\vartheta$ and Schrijver $\vartheta'$ duals are exact pure-scalar HiGHS LPs** (zero matmul, `13` edge pairs + `11` non-edge pairs, `14` canonical Fourier modes). Solving both primal and dual exactly revealed:

- `vt(Q_H) = vt'(Q_H) = 5.2167547527 = vt(C_7)^3 / 7` (`gap = 0.0000000000`!).
- `vt(Q_Hbar) = vt'(Q_Hbar) = 9.3928126436 = 49 / vt(Q_H)` (`gap = 0.0000000000`, with strictly positive interior `min X_0(E) = +0.00348807 > 0`!).
- **Degenerate optimal $\vartheta$-face of `Q_H`:** Unconstrained primal $X_0(Q_H)$ has **strictly negative** entries `-0.00259948` at `{(0,3), (2,5)}`, **yet** the Schrijver-optimal $X'(Q_H) \ge 0$ achieves the **exact same** optimum `5.2167547527` via the **exact closed-form factorization**:
  $$\mathbf{X'(Q_H)(a, b) = 7 \cdot X_0(a) \cdot X_0(2b) \cdot X_0(2a + b)} \qquad \forall (a, b) \in \mathbb{Z}_7^2$$
  (verified: `nz_on_E(Q_H) = 0/26`, `49 * sum = 5.2167547527` exact, active Fourier modes = exact 27-point image of $\{0,3,4\}^3$ with eigenvalues $\mathrm{eig}_0^3 \cdot u_1^{|c|}$!).
- **Exact zeros of `X'(Q_H)` on $S_{Q_H}^c$:** `{(0,3), (0,4), (1,5), (3,0), (4,0), (6,2)}` (`6` extra vertices = `3` symmetric pairs!).
- **Define $Q_H^+$ on $\mathbb{Z}_7^2$** with $S_{Q_H^+} := S_{Q_H} \cup \{(0,3),(0,4),(1,5),(3,0),(4,0),(6,2)\}$ (`32`-regular, **only `16` non-edges**!):
  1. **Exact co-normal-product identity (`verified True`, `32/32`):**
     $$S_{Q_H^+} = \big\{(a,b) \neq (0,0) : a \in \{\pm 1\} \;\lor\; 2b \in \{\pm 1\} \;\lor\; 2a+b \in \{\pm 1\}\big\} \implies \mathbf{\overline{Q_H^+} \;=\; \big(\overline{C}_7^{\boxtimes 3}\big)[H^\perp]},$$
     where $H^\perp = \{(x,y,z) \in \mathbb{Z}_7^3 : 2x + 4y - z \equiv 0 \pmod 7\}$ satisfies $(2,4,-1)\cdot(1,2,3) \equiv 0 \pmod 7$!
  2. **Tighter sandwich (verified `alpha(Q_H^+) = 4`):**
     $$\overline{K}_7 \boxtimes Q_H^+ \le \overline{K}_7 \boxtimes Q_H \le C_7^{\boxtimes 3}, \qquad \vartheta(Q_H^+) = \vartheta'(Q_H^+) = \vartheta(Q_H) = 5.2167547527.$$
  3. **Branch B & Equality consequence:**
     - **One-way equality:** $\Theta(Q_H^+) = \vartheta(Q_H^+) \implies \Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ — strictly *sharper* target than $Q_H$ (`32` vs `26` edges, `16` vs `22` non-edges)!
     - **Branch B pinning:** $\Phi(C_7) < \vartheta(C_7) \implies \Phi(Q_H^+) \le \Phi(Q_H) \le \Phi(C_7)^3/7 < \vartheta(Q_H^+)$ and $\Phi(\overline{Q_H^+}) \ge 49/\Phi(Q_H^+) > \vartheta(\overline{Q_H^+}) = 9.3928126436$, while $\overline{Q_H^+} \le \overline{C}_7^{\boxtimes 3}$.
     - **Crucial open question (Move 41):** Is $\alpha((Q_H^+)^2) = 21$ (matching $Q_H^2$) or strictly $< 21$? And does `B49` 3-color tracial `alpha_qc(Q_H^+)` drop strictly below `5` (toward $\alpha = 4$)?

---

### 1.3 Proposal `T3-2` — `odd-F_1` Parity Functional vs `T1-1*` No-Go & Weighted-`C_5` Co-Homomorphism Ceiling

1. **Escaping `Thm T3-1-NoGo` on `H_9`:** Unlike $C_7$ ($X_0 \ge 0$) and $Q_H$ (degenerate face containing $X' \ge 0$), `H_9` has a **unique** $X_0(H_9)$ with $X_0(1,4) = -0.01712164 < 0$, so `odd-F_1`-only captures `99.0%` of the full Schrijver gap at both `k=2` (`3.30869938`) and `k=3` (`3.30886855`) — beating `Thm T1-1*` (`3.308928` at `k=2`, `3.309270` at `k=3`).
   - **Honest scope:** Even if $\Psi_{\mathrm{odd}}(H_9) := \lim_{k\to\infty} \vartheta'_{\mathrm{odd}}(H_9^k)^{1/k} < \vartheta(H_9) = 3.313539$, since $H_9 \le C_7$ this only proves a non-$\vartheta$ separation **on $H_9$** (and gives a clean finite laboratory to build a **global** non-PSD/non-positive-map $\Phi$ escaping `B16+B38+B39`). To hit `C_7` directly, any candidate $\Phi$ extracted from `odd-F_1` (or `B49`) must be evaluated on `C_7`, $\overline{C}_7$, `Q_H^+`, and `G_27`.
2. **Track W-style Reverse Pinning (`C_5[P] <= H_r[w] <= C_7^k`):** Since `P* = C_5[359,19,8,8,348]` only forces $\Phi(C_5[P^*]) < \vartheta_w(P^*)$ when $\Phi(C_7) < 3.2589102$, any productive Track W effort for FLT Branch B must search **not** for bigger `P*` powers (trophy hunt!), **but** for a weighted blowup $G[w] \le C_7^{\boxtimes k}$ whose **provable** capacity $\Theta_w(G[w])^{1/k}$ exceeds $3.2589102$ — or a **weighted $C_5$** graph $C_5[P]$ whose **complement** satisfies $\overline{C}_7^{\boxtimes k} \le \overline{C_5[P]}$ with $\Phi(\overline{C_5[P]})^{1/k} < 2.148003$.

---

## 2. Branch A Stress-Test — What Survives Keyed-Flat / Non-Periodic / `C23`-Style Substitutions?

To stress-test **every** forced rigidity property assumed by Branch A ($\Theta(C_7) = \vartheta(C_7) \implies \mathcal{F}_A \implies \bot$), we constructed and **verified with zero conflicts** three progressively wilder optimal `C_5` codes (all achieving exact $\alpha = \vartheta(C_5)^n$):

1. **`KF` (`C_5^4`, `25v`):** $\{(u, 2u, v+u^2, 2v)\}$ — quadratic shift, `diff-closure = 225/625`, `shift +s overlap = 0/25` (`s=1..4`), `4` inner periods `[(0,0,t,2t)]`.
2. **`KF_chiral` (`C_5^4`, `25v`):** switches chirality $(v+u^2, 2v)$ for $u \in \{0,1\}$ vs $(v+u^2, 3v)$ for $u \in \{2,3,4\}$ — **`0` nonzero translation periods in $\mathbb{Z}_5^4$**!
3. **`I_3(f)` (`C_5^6`, `125v` — **Triangular Keyed-Flat**):** for arbitrary functions $f_j: \mathbb{Z}_5^{j-1} \to \mathbb{Z}_5$,
   $$I_m(f) := \big\{(u_1,\dots,u_m, v_1,\dots,v_m) \in \mathbb{Z}_5^{2m} : v_j \equiv 2u_j + f_j(u_1,\dots,u_{j-1}) \pmod 5\big\}.$$
   *(3-line proof of exact independence: if $u \neq u'$, let $j$ be the smallest index with $u_j \neq u'_j$; then $f_j(u_{<j}) = f_j(u'_{<j})$, so $v_j - v'_j \equiv 2(u_j - u'_j) \pmod 5$, hence $(u_j, v_j) \not\sim_{C_5^2} (u'_j, v'_j)$.)*

### 2.1 Exact Verified Output Table

| Code | `|periods|` | `b0_raw` | `b0_bar` (`n`-shift avg) | `b0_k2` | Raw `L2 / q^{-2n/3}` | `bar` `L2 / q^{-2n/3}` | `bar` `H_cyl2 / 2` | `bar` `max|phat|^2` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_5^4` `KF`** | `4` | `9.86e-34` | `9.86e-34` | `9.86e-34` | `2.9240x` | `0.8187x` | **`1.54012`** | `0.13090` |
| **`C_5^4` `KF_chiral`** | **`0`** | `9.86e-34` | `9.86e-34` | `9.86e-34` | `2.9240x` | `0.9064x` | **`1.52665`** | `0.10177` |
| **`C_5^4` `KF_no_sub`** | **`0`** | `9.86e-34` | `9.86e-34` | `6.41e-34` | `2.9240x` | `0.8772x` | **`1.53357`** | `0.10177` |
| **`C_5^6` `I_3(f)` (block)** | `4`* | `1.64e-32` (`729/729`) | — | — | `5.0000x` (`5^6/5^4`)* | — | **`1.60944` (= `ln 5`!)** | — |
| **`C_5^6` `I_3(f)` (interl.)** | `4`* | `1.64e-32` | — | — | — | — | **`1.58280`** | — |

*\*For `I_3(f)`, `k=1, 2, 3` consecutive windows in block order ALL give **exact `H/k = ln 5 = 1.60944 = 2 ln vt(C_5)`** (maximal possible entropy, `supp = 5^k/5^k`, uniform marginals!), and interleaved gives `k=1: 1.60944, k=2: 1.58280, k=3: 1.54714`.*

### 2.2 Verdict Matrix: Which Branch A Rigidity Claims Survive Keyed-Flat / `C23` Row-Dependent Substitutions?

| Branch A Rigidity Claim | Survives `KF_chiral` & `I_m(f)`? | Exact Reason |
| :--- | :---: | :--- |
| Full-$n$ `p_hat|_{B_0^{(n)} \setminus \{0\}} = 0` | **YES** | Exact consequence of independence + tensor product $L_{u_1}^{\otimes n}$; `1.64e-32` on all `729/729` freqs of `I_3(f)`. |
| Full-$n$ `H_0/n, H_1/n, H_2/n -> ln vt` (raw $\mu_n$) | **YES** | Holds for any sequence of flat independent sets with $|I_n|^{1/n} \to \vartheta$ (note `H_2/n = ln|I_n|/n` for uniform $p_n$). |
| Full-$n$ **`||p_n||_2^2 <= 7^{-2n/3}`** (and $n$-shift average $\bar\mu_n$ up to factor $n$) | **YES (asymptotically!)** | $\|\bar p_n\|_2^2 \ge \frac{1}{n |I_n|} = e^{-(\ln\vartheta + o(1))n}$. For `C_7`, $\ln\vartheta = 1.199262 < 1.297273 = \frac{2}{3}\ln 7$ (gap `0.098012` per coordinate); for `C_5`, `I_m(f)` gives $\frac{5^{n/6}}{n} \to +\infty$! *(Warning: fails at finite `n=4` after shift-averaging: `0.9064x` on `KF_chiral`!)* |
| `RLT-3 + off_0 = 0` (`Move 31`) & `Track M` $E_{d,k}=0$ (`Move 40A`) | **YES** | Valid inequalities for *every* independent set $I \subseteq C_7^{\boxtimes n}$, zero symmetry/periodicity assumed. |
| Fixed-$k$ `H(\mu_\infty^{(k)})/k -> ln vt` or `h_k <= ln vt` (`P_k^stat`) | **DEAD** | Killed by `I_m(f)`: weak* limit as $m\to\infty$ with random $f_j$ is **i.i.d. $\mathrm{Unif}(\mathbb{Z}_5)^{\otimes \mathbb{Z}}$** (`H/k = h_k = ln 5 = 2 ln vt` for ALL fixed $k$!). Limit $n\to\infty$ then $k\to\infty$ gives only the trivial one-way bound $h_{\mathrm{KS}}(\mu_\infty) \ge \ln\vartheta$. |
| Global periodicity, linear subgroup, or `C100/C101/C111` stability | **DEAD (as assumptions)** | `KF_chiral` has `|periods| = 0`; `C100/C101/C111` (Move 39C) are empirical measurements on 5 finite sets `I_367..I_134705`, never proved from independence + `B_0 = 0`. |
| Local fixed-span Fourier peak `|phat(xi)|^2 = 1` | **DEAD** | In `I_m(f)` (block order), every consecutive frequency of span `< m` has `|phat| = 0`; in `KF_chiral` shift-average, `max|phat|^2` drops from `1.0` to `0.10177`. |
| Global `S_n`-averaged `||p||_2^2 <= 7^{-2n/3}` (`B_n`) | **CAUTION** | `n!` averaging destroys `||p||_2^2` in general; `B_n` is only an upper-bound test for `B_n`-symmetric vertices of $\mathcal{P}_n$ (`0.1209x` at `n=15` on `C_7` vs `p_1^n` beating `1.0` on `C_5`). |

> **Sharpest Lesson for Branch A:** Any valid Ribet-style contradiction killing $\mathcal{F}_A$ **must act on the full-$n$ distribution $p_n \in \mathcal{P}_n$** (like `||p_n||_2^2 <= 7^{-2n/3}` or full-$n$ `RLT-3 + off_0=0` / `Track M`), **never** on a fixed-$k$ cylinder marginal $\mu_\infty^{(k)} \in \mathcal{P}_k^{\mathrm{stat}}$!

---

## 3. Calibration Quartet Verification Matrix

| Proposal / Result | `C_5` ($\Theta=\vartheta=\sqrt{5}$) | `C_5^4` KF (+ `KF_chiral`, `I_3(f)`) | `W32.3` ($C_7$ vs $\overline{C}_7$) | Haemers `G_27` ($\alpha=6, \Theta\le 7 < 9$) |
| :--- | :---: | :---: | :---: | :---: |
| **`T3-0` (Frey pinning)** | **PASS** — explicitly distinguishes $\Delta_{C_5}(\mathcal{G})$ from $\Delta(\mathcal{G})$ (`\overline{\chi}_f(C_5)=2.5`). | **PASS** — universal $\Delta(\mathcal{G})$ axioms never assume linearity/periodicity. | **PASS** — $\Phi(\overline{C}_7)\in(2.109916,\sqrt{5}]$ on $\Delta_{C_5}(\mathcal{G})$; $(2.109916, 7/3]$ unconditionally. | **PASS** — $\mathcal{H}_{\mathbb{F}_2}(G_{27})=7$ confirms $\Phi$ need *not* obey $\Phi \le \vartheta$ ($\Phi(\overline{G}_{27})\ge 27/7 > 3$). |
| **`T3-1a` (`Thm T3-1-NoGo`)** | **PASS** — proves `lim vt'(C_5^{5m}[T_{U_5}])^{1/(5m)} = sqrt(5)` (`M_T=3.82 <= 29.005` at `m=1`). | **PASS** — `T_{U_5}` captures `KF` and `I_m(f)` asymptotically without contradiction. | **PASS** — preserves `vt(C_7)vt(Cbar_7)=7`. | **N/A** (specifically targets $X_0 \ge 0$ uniform-type slices). |
| **`T3-1b` ($Q_H^+$ Supergraph)** | **PASS** — `C_5^3 / <(1,2,3)>` is exact `25v` `C_5`-analogue (`vt = sqrt(5)`, test in M41). | **PASS** — exact graph co-homomorphism, independent of code structure. | **PASS** — $\overline{Q_H^+} \le \overline{C}_7^{\boxtimes 3}$ & $7\Phi(Q_H^+) \le \Phi(C_7)^3$ reproduces exact $\Phi(C_7)\Phi(\overline{C}_7)\ge 7$. | **PASS** — $Q_H^+$ has exact $\vartheta=\vartheta'=5.216755$; no conflict with `G_27`. |
| **`T3-2` (`odd-F_1` Parity)** | **PASS** — `C_5` has $X_0 \ge 0$, `F_1 = ∅` (`odd-F_1` = `vt`). | **PASS** — does not touch independent-set structure. | **PASS** — `C_7, Cbar_7` both have $X_0 \ge 0$, `F_1 = ∅`. | **PASS** — `G_27` has `X_0 \ge 0`, `F_1 = ∅` (`vt' = vt = 9`). |
| **`T3-3` (`Thm T3-STRESS`)** | **PASS** — `||p_n||_2^2 <= 5^{-2n/3}` *violated* asymptotically (`5^{n/6}/n -> ∞`). | **PASS** — explicitly constructed & verified on `KF`, `KF_chiral`, `KF_no_sub`, `I_3(f)`. | **PASS** — independent of `W32.3`. | **PASS** — independent of `G_27`. |

---

## 4. Falsifiable Zero-Matmul Kill-Tests for Moves 41–43 (Zero Trophy Hunting)

All tests strictly obey the **zero-matmul compute law** (`uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + Rader-7 butterflies; **0** `@`, `dot`, `matmul`, `einsum`, `eig`, `svd`, `dgemm`/`cblas`/`lapack`, AST-verified).

### Move 41 — `Q_H^+` Exact Anatomy & `C_5` Analogue Calibration (`wick` CPU + local HiGHS scalar LP)
- **Zero-matmul implementation:** Represent $Q_H^+$ (`49v`, `16` non-edges) as a single `uint64` non-adjacency mask per vertex (`(a,b) -> (a, 2b, 2a+b)` coordinate LUT in `uint8`). For $(Q_H^+)^{\boxtimes 2}$ (`2,401v`), use `38 × uint64` bitsets or implicit `uint8` `CLOSE7` on `(a, 2b, 2a+b)` — zero matmul.
- **Exact kill-tests:**
  1. Compute exact **$\alpha((Q_H^+)^2)$** (`<= 21 = alpha(Q_H^2)`): **Kill/Promote:** if $\alpha((Q_H^+)^2) < 21$ (strictly below `Q_H^2`), $Q_H^+$ is a strictly sharper Branch B / `B49` test graph inside `C_7^3`'s exact $\vartheta$-hyperplane; also check `Q_H^+` `B49` 3-color tracial `alpha_qc(Q_H^+)` vs `alpha=4` (only `16` non-edges -> tiny LP/SDP, zero-matmul verified via scalar Fourier/SCS check; note avoid dense matmul in verifier!).
  2. Calibrate on the **`C_5` analogue** $Q_{H_5} := C_5^3 / \langle(1,2,3)\rangle$ (`25v`, $\vartheta = \sqrt{5}$): compute `vt'(Q_{H_5})`, `X'(Q_{H_5})`, and `Q_{H_5}^+` (`S_or` pullback) using pure-scalar HiGHS LP on $\mathbb{Z}_5^2$ (`0.05 s`).
  3. Compute exact **`vt'(Q_H^2)` and `vt'((Q_H^+)^2)`** via pure-scalar HiGHS LP on $\mathbb{Z}_7^4$ (orbit-reduced by $\mathbb{Z}_2 \times S_2$ and $Q_H$ automorphisms -> `~150` variables, **zero matmul**!). Test if `sqrt(vt'((Q_H^+)^2)) < 5.216755` (wait: `vt'(Q_H^+)=vt(Q_H^+)`, so `vt'((Q_H^+)^2) = vt^2` too, since `X'^{\otimes 2} \ge 0`! **Quick sanity check:** verify it equals `5.216755^2` to `1e-9` as a bug-free control for Move 42!).

### Move 42 — `H_9^4` Exact `odd-F_1`-Only Scaling Test (Does `odd-F_1` Beat `O(1/k)` Collapse?)
- **Zero-matmul implementation:** Encode $H_9^4$ (`6,561v`) via `uint16` base-9 digits + `uint64` conflict masks + `Z_2` involution `[5,4,3,2,1,0,8,7,6]` orbit LUT (`n_diag`, `n_odd_F1`, `n_oth` computed purely by `XOR`/LUT indexing, no matrix products). Evaluate primal-dual feasibility with zero-matmul Lanczos/PDHG or exact symmetry-reduced scalar bounds.
- **Falsifiable kill-criterion:** Track `r_k := vt'_odd(H_9^k)^{1/k}` vs `vt(H_9) = 3.31353862` (`k=1: 3.308519`, `k=2: 3.308699`, `k=3: 3.308869`):
  - **KILL `odd-F_1` asymptotic gap** if `k * (vt(H_9) - r_k)` stays constant or shrinks at `k=4` (matching `Thm T1-1*`'s `-0.0229 / k` collapse, predicted `r_4 >= 3.3095`? Note `k=2 -> 3` delta was `+0.000169`, vs `3.313539 - 3.308869 = 0.004670`, so `k*(vt - r_k)` went `0.0050 -> 0.0097 -> 0.0140` — **GROWING**, not constant!).
  - **PROMOTE `odd-F_1`** if `r_4 <= 3.30905` (confirming sub-`3.3135` asymptotic trajectory!) — then immediately test generalizing `odd-F_1` from a graph involution to a **universal co-homomorphism-monotone** parity cone escaping `B16+B38+B39`!

### Move 43 — Full-$n$ `||p_n||_2^2 <= 7^{-2n/3}` Dual-Certificate Audit on `C_7` vs `I_3(f)` (Branch A Killer Test)
- **Zero-matmul implementation:** `Rader-7` butterflies (`0` matmul, exact `2e-14` accuracy) + `uint8 Z/256Z` coordinate shifts for `C_7^n` (`n = 3, 4, 5`) and `Rader-5` / direct DFT for `C_5^6` `I_3(f)`.
- **Falsifiable kill-criterion:** On the exact **`u_1`-face $\mathcal{P}_n$** (WITHOUT fixed-$k$ stationarity!), test the **dual feasibility** of a single-parameter Rényi-2 witness proving $\|p\|_2^2 \le 7^{-2n/3}$ via **Parseval + `B_0 = 0` + nonnegativity (`p >= 0`)**:
  - Specifically, check whether the **optimal dual multiplier** $\lambda_n \in \mathbb{R}^{B_0^{(n)}}$ separating $p \in \mathcal{P}_n$ from $\{p : \|p\|_2^2 > 7^{-2n/3}\}$ admits a **tensor-submultiplicative / Rényi-hypercontractive** structure on `C_7^{3,4}` that **fails** on `C_5^4` (`KF_chiral`) and `C_5^6` (`I_3(f)`).
  - **Immediate kill:** If ANY point in $\mathcal{P}_5$ (full unsymmetrized `C_7^5`, `16,807v`, `Rader-7` Frank-Wolfe!) exceeds `7^{-10/3} = 0.00152416` (`ratio > 1.0001`), then **`||p||_2^2 <= 7^{-2n/3}` is FALSE as a universal Branch A contradiction** (forcing a pivot to `H_2/n` or `Track M` `E_{d,k}=0`!). If `max ratio <= 1.0000` (with `H_3 ⊗ p_2*` saturating `0.8459x`), extract the exact `H_3`-uniqueness dual gap!

---

## 5. Honest Open Gaps & Summary Handoff

- **Open Gap 1 (Branch B):** Neither $H_9 \le C_7$ nor $Q_H^+ \le Q_H \le C_7^3/\overline{K}_7$ by itself contradicts $\Phi(C_7) < \vartheta(C_7)$ without either (a) a lower bound $\Theta(Q_H^+) > 4.94415$ (or $\Theta(G[w])^{1/k} > 3.25891$) or (b) a genuinely **non-PSD, non-positive-map, non-rank** global spectral point $\Phi$ escaping `B16+B38+B39` (with `odd-F_1` on `H_9^k` being our sharpest finite laboratory, pending Move 42!).
- **Open Gap 2 (Branch A):** `I_m(f)` kills all fixed-$k$ $\mathcal{P}_k^{\mathrm{stat}}$ contradictions; **full-$n$** `||p_n||_2^2 <= 7^{-2n/3}` survives **100%** of tests so far (`16/16` in M25A, all M26B, and asymptotically immune to `KF_chiral` and `I_m(f)`), so Move 43's full-$n$ `C_7^5` `Rader-7` dual test is the highest-leverage Branch A falsifier on the board.
- **No finite-power trophy hunts** proposed anywhere in this memo. Every Move 41–43 test is falsifiable, zero-matmul, and directly attacks the $\Theta(C_7)$ vs $\vartheta(C_7)$ contradiction architecture.
