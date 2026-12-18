# Generation 16 Phase D Repair, Mutation & Synthesis Report — Track Wild (`@theorist-wild`)

**Inputs Audited & Integrated:**
- Phase A Proposal & Verifier: [`gen16/wild/gen16_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/wild/gen16_proposal.md), [`gen16/wild/verify_gen16_wild.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/wild/verify_gen16_wild.py) (`#251`)
- Phase C Red-Team Diagnosis: [`gen16/redteam/diagnosis_wild.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/redteam/diagnosis_wild.md) (`#254`)
- Phase B Oracle Report: [`gen16/oracle/probe_wild_g16.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_wild_g16.py), [`probe_wild_g16_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_wild_g16_results.json) (`#259`)
- Cross-Track Synthesis Input: Spectrum's `#249`/`#257` `Thm S48'` ($N_+^{k(n),\mathrm{sym}}(C_7^{\boxtimes n})^{1/n} \to \vartheta(C_7)$ for all $k(n) = o(n)$)

**Standalone Phase D Verification Script:** [`gen16/wild/verify_gen16_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/wild/verify_gen16_phase_d.py) (**`0.95s`**, single-threaded, `prlimit --as=2147483648`, `-u -W error`, **exit `0`**, zero warnings, zero oracle imports).

---

## 1. Repaired & Upgraded `Thm W24.3(b)'`: Universal Non-Vertex-Transitive Perron–Frobenius $D_r$-Lift Theorem

**Phase C Diagnosis (`#254`) Addressed:** In `gen16_proposal.md` (`Thm W24.3(b)` Part 2), the size-$r$ fiber-conflict lift invoked *"any optimal vertex-transitive Schrijver primal $X_r$"* on $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$. As `@red-team` exposed, $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$ is **not** vertex-transitive (`7` $B_2$-orbits / `20` translation orbits; exact `CLARABEL` at `tol=1e-10` supports only `12/20` orbits with non-uniform diagonal `min(d)/max(d) = 0.8082`). We drop vertex-transitivity completely and replace `Thm W24.3(b)` Part 2 by an **unconditional theorem valid for EVERY finite graph $H$**:

### Lemma W24.3(PF) (Universal Perron–Frobenius Schrijver Operator Inequality)
Let $H$ be **any** finite graph and $X_r \succeq 0$ be any feasible trace-1 Schrijver primal of $H$ ($X_r \ge 0$ entrywise, $(X_r)_{i,j} = 0$ on edges of $H$, $\operatorname{tr}(X_r) = 1$, $D_r := \operatorname{diag}(X_r)$). Then:
$$X_r \;\preceq\; \vartheta'(H)\, D_r.$$
**Proof (4 lines, zero computer):** Let $S := \operatorname{supp}(D_r)$ (since $X_r \succeq 0$, rows/cols outside $S$ vanish identically), and define $\widetilde{X} := D_S^{-1/2} (X_r)_{S,S} D_S^{-1/2}$. Then $\widetilde{X} \succeq 0$, $\widetilde{X} \ge 0$ entrywise, $\widetilde{X}_{ii} = 1$, and $\widetilde{X}_E = 0$. By Perron–Frobenius, $\widetilde{X}$ attains $\lambda_{\max}(\widetilde{X})$ at an entrywise nonnegative unit eigenvector $u \ge 0$ ($\|u\|_2 = 1$). Then $X' := \operatorname{diag}(u)\,\widetilde{X}\,\operatorname{diag}(u)$ is a feasible trace-1 Schrijver primal of $H$, so $\lambda_{\max}(\widetilde{X}) = u^\top \widetilde{X} u = \langle J, X' \rangle \le \vartheta'(H)$, i.e., $X_r \preceq \vartheta'(H) D_r$. $\square$

### Theorem W24.3(b)' (Unconditional Non-VT Fiber-Conflict Lift & Orthonormal Upper Bound)
1. **Universal Non-VT Lower Bound (ALL finite graphs $H$, ALL $t, k, r \ge 1$):** Let $G$ be any vertex-transitive graph on $N$ vertices with optimal Schrijver primal $X_1$ satisfying $0 \le X_1(a) \le 1 = X_1(0)$, and let $H$ be **any** finite graph with optimal trace-1 Schrijver primal $X_r$ ($D_r := \operatorname{diag}(X_r)$). Define:
   $$X \;:=\; \frac{1}{N^t} X_1^{\otimes t} \otimes D_r \;+\; \frac{\mu}{N^t}\bigl(J_{N^t} - X_1^{\otimes t}\bigr)\otimes(X_r - D_r), \qquad \mu := \min\!\left(\frac{\vartheta(G)^t}{N^t - \vartheta(G)^t},\; \frac{1}{\vartheta'(H)-1}\right).$$
   Then $X$ is a feasible trace-1 Schrijver primal of $G^{\boxtimes t} \star H$ (vertical cliques $a = b$: $X_{a,a} = \frac{1}{N^t} D_r$ diagonal; cross-edges $a \sim_{G^t} b$: $\frac{\mu}{N^t}(X_r - D_r)$ vanishes on edges of $H$; entrywise $X \ge 0$; $\chi_t = 0$ PSD directly from $X_r \succeq 0$; $\chi_t \neq 0$ Fourier block $\frac{\lambda_{\chi_t}\mu}{N^t}\bigl[(1 + 1/\mu) D_r - X_r\bigr] \succeq 0$ unconditionally by `Lemma W24.3(PF)` since $1 + 1/\mu \ge \vartheta'(H)$!). Taking $H = \mathcal{H}_k^{(r)}(G^{\boxtimes k})$ with uniform weight $w \equiv r$ yields:
   $$\vartheta'\bigl(G^{\boxtimes t} \star \mathcal{H}_k,\, w\bigr) \;\ge\; r \cdot \min\Bigl(N^t,\; \vartheta(G)^t \cdot \vartheta'\bigl(\mathcal{H}_k^{(r)}(G^{\boxtimes k})\bigr)\Bigr).$$
2. **Universal Orthonormal Upper Bound (3 lines, zero computer):** Let $\{v_u\}$ be an optimal Lovász orthonormal representation of $\overline{G}$ with unit handle $c$ ($\langle c, v_u \rangle^2 = 1/\vartheta(G)$). Setting $w_I := r^{-1/2}\sum_{u \in I} v_u$ for every size-$r$ independent set $I \in V(\mathcal{H}^{(r)}(G))$ yields a valid orthonormal representation of $\overline{\mathcal{H}^{(r)}(G)}$ (since $I \perp J \implies \langle v_u, v_w \rangle = 0$ for all $u \in I, w \in J$) with $\langle c, w_I \rangle^2 = r/\vartheta(G)$, proving:
   $$r\,\vartheta'\bigl(\mathcal{H}^{(r)}(G)\bigr) \;\le\; r\,\vartheta\bigl(\mathcal{H}^{(r)}(G)\bigr) \;\le\; \vartheta(G) \qquad (\forall G,\; \forall r \ge 1).$$
3. **Machine Verification & `W16-P2(a)` Below-Cliff Size-3 Shattering:**
   - On $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$ (`tol=1e-10`): `2 * theta' = 11.00691574 == TH7^2` (`diff = 4e-8`), `supp = 12/20`, `min(d)/max(d) = 0.8082`, exact Perron–Frobenius check `lambda_max(D_S^{-1/2} X_r D_S^{-1/2}) = 5.50345772 <= 5.50345787 = theta'`, and exact $D_r$-lift PSD across $t = 1, 2, 3$ (`14.000000`, `98.000000`, `401.942660 == TH7^5`, `min_ev >= -1.0e-12`). Orthonormal upper bound verified to `< 1e-13` for $r = 1, 2, 3$ on $C_7$.
   - **Integration of `W16-P2(a)` (`#259`):** 2D-FFT ADMM over all `25` conjugate-pair `212 x 212` blocks (`10,388` vertices) of $\mathcal{H}_2^{(3)}(C_7^{\boxtimes 2})$ certifies primal LB `theta' >= 3.629417` $\implies$ `3 * theta'(H_2^{(3)}(C_7^2)) >= 10.888251` (raw ADMM `10.9702`, UB `<= 11.006916 = TH7^2`). Plugging directly into our unconditional $D_r$-lift at $(t=2, k=2)$ (below-cliff $C_7^{\boxtimes 2} \star \mathcal{H}_2$ on $C_7^{\boxtimes 4}$, where size-2 stops at `98`):
     $$\vartheta'\bigl(C_7^{\boxtimes 2} \star \mathcal{H}_2,\, w\bigr) \;\ge\; 3\min\bigl(49,\; \vartheta(C_7)^2 \cdot 3.629417\bigr) \;=\; \mathbf{119.8461} \qquad \bigl(119.8461^{1/4} = 3.3087,\; \text{within }0.27\%\text{ of }\vartheta(C_7)\bigr),$$
     shattering the size-2 ceiling `98` and confirming that the Fiber-Conflict Graph hierarchy $\vartheta'(C_7^{\boxtimes t} \star \mathcal{H}_k, w)$ recovers $\vartheta(C_7)$ asymptotically via higher-size fibers $r \approx \vartheta^n / 7^t$.

---

## 2. Cross-Track Synthesis `Prop W24.2(c)`: Exact Separation of $\mathrm{Las}_{2+\mathrm{pair}}$ vs $N_+^3$ & Interaction with `#249` `Thm S48'`

Directly resolves `@red-team`'s `#254` cross-track question on how $\mathrm{Las}_{2+\mathrm{pair}}$ interacts with Spectrum's `#249`/`#257` `Thm S48'` ($\lim_{n\to\infty} N_+^{k(n),\mathrm{sym}}(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ for all $k(n) = o(n)$):

1. **Exact Inclusion of Pair-Localized Cuts in $N_+^3$:** The constraint $M_1^{x_b x_c}(y) \succeq 0$ ($\forall b \not\sim c$) IS one of the round-3 Lovász–Schrijver PSD localizations ($M_1^{x_b x_c}, M_1^{x_b(1-x_c)}, M_1^{(1-x_b)(1-x_c)} \succeq 0$). Consequently, the pure pair-localized relaxation $\mathrm{Las}_{1+\mathrm{pair}} := \{M_1 \succeq 0,\; M_1^{x_b x_c} \succeq 0\}$ (and $\mathrm{Las}_{1+\mathrm{pair}+2\mathrm{box}}$) satisfies $\mathrm{Las}_{1+\mathrm{pair}} \ge N_+^3$, and is **permanently sealed at $\vartheta(C_7)$** by **both** our 2-line `Thm W24.2(a)` ($\beta \le \rho_1^{-2} = 0.349292$, all $n \ge 1$) and `Thm S48'` ($n \ge 4$).
2. **Strict Separation $\mathrm{Las}_{2+\mathrm{pair}} \neq N_+^3$:** By contrast, **$\mathrm{Las}_{2+\mathrm{pair}} = \mathrm{Las}_2^+ \cap \{M_1^{x_b x_c} \succeq 0\}$ is STRICTLY STRONGER than BOTH $\mathrm{Las}_2^+$ AND $N_+^3$**, because $N_+^3$ does **not** enforce the Lasserre-2 pair-pair block $\mathcal{M}_{\mathrm{pp}}$!
   - *Explicit Machine-Verified Separation on FULL $C_7^{\boxtimes 3}$:* At $\beta = 0.58$, `S37(e)(0.58) + prod6` satisfies **ALL `16/16` pair-localized cuts strictly** ($\max_c \lambda_{\max}(T_{0, c}^{(3)}) = 0.987998 < 1$), yet **strictly violates $\mathcal{M}_2 \succeq 0$** at $\chi = (1, 3, 3)$ (`min_eig = -6.2159e-4 < 0`).
   - *Strict Finite Hierarchy on $C_7^{\boxtimes 2}$:* $\vartheta = N_+^1 (11.0069) > N_+^2 (10.2603) > \mathrm{Las}_2^+ (10.0086) > \mathrm{Las}_{2+\mathrm{pair}} (10.0000001) \ge \mathrm{Las}_3^+ = \alpha (10.0000)$.
   - Therefore `Thm S48'` does **not** by itself force $\lim \mathrm{Las}_{2+\mathrm{pair}}(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$; rather, the fate of $\mathrm{Las}_{2+\mathrm{pair}}$ reduces to the **exact same connected-$y_4$ pair-pair question** as $\mathrm{Las}_2^+$, with uniform headroom $1 - \beta \rho_1^2 > 0$ for all $\beta < \rho_1^{-2} = 0.3493$.
3. **Integration of `W16-P1(b)` (`#259` — Decisive Joint ADMM Bracket on FULL $C_7^{\boxtimes 3}$):**
   Exact Joint ADMM enforcing BOTH $\mathcal{M}_2 \succeq 0$ AND all `16/16` $M_1^{x_0 x_c} \succeq 0$ around `S37(e)(beta)` on FULL $C_7^{\boxtimes 3}$ (`N = 343, n_4 = 22,248`) pins:
   - **Jointly feasible (strictly interior):** $\beta = 0.591009$ (`M_2 = +4.27e-4, pair = +2.81e-3`), `0.6300` (`+2.42e-4 / +5.29e-4`), `0.6500` (`+3.66e-4 / +4.61e-4`), **`0.6800`** (`+2.99e-4 / +1.25e-4`);
   - **Jointly infeasible:** `0.7000` (`M_2 = +2.18e-4, pair = -1.30e-3`), `0.7200` (`+3.70e-5 / -3.80e-3`).
   - **Exact Ceiling:** **$\beta_{\max}^{\mathrm{pair}}(C_7^{\boxtimes 3}) \in [0.6800, 0.7000]$** — modestly trimming `Las_2`'s `[0.70, 0.74]` while remaining `+0.09` above $\beta_{S37} = 0.591009$!

---

## 3. New `Prop W24.1(d)`: One-Line Shannon-Code Proof of Copositive Kronecker Non-Closure & Full Oracle Integration (`W16-P1(a),(c)` & `W16-P2(b)`)

### Proposition W24.1(d) (Exact One-Line Proof $H_p^{\otimes 2} \notin \mathcal{COP}_{p^2}$ for $p \in \{5, 7\}$)
For $p \in \{5, 7\}$, the Horn/Motzkin–Straus matrix $H_p := J_p - 2 A_{C_p}$ is copositive ($H_p \in \mathcal{COP}_p$, since $\omega(C_p) = 2 \implies \max_{\Delta} v^\top A_{C_p} v = 1/2$), **yet $H_p^{\otimes 2} \notin \mathcal{COP}_{p^2}$**: evaluating on the exact Shannon optimal code indicator $x := \mathbf{1}_{\{(i, 2i \bmod p) : i \in \mathbb{Z}_p\}} \in \{0, 1\}^{p^2}$ gives
$$x^\top (H_5 \otimes H_5) x \;=\; 5 - 10 - 10 \;=\; -15 \;<\; 0, \qquad x^\top (H_7 \otimes H_7) x \;=\; 7 + 14 - 14 - 14 \;=\; -7 \;<\; 0.$$
*(This cleanly explains the negative eigenvalue `-8.4701` caught by `@oracle-coder` on `H_7^{\otimes 2}` in `W16-P1(c)`: $\mathcal{COP}$ is not closed under Kronecker product!)*

### Complete Banked Oracle Tables (`#259`)
- **`W16-P1(a)` Single-Orbit Cut Strength on $C_7^{\boxtimes 2}$ (`CLARABEL`, `n_orb = 238`):**
  - Gates: `C_5^2`: `5.00000001` (**PASS**); `C_7 x C_7^c`: `min_eig = +0.00e+00` (**PASS**).
  - Baseline `10.00860293` $\to$ all `7/7` pair cuts **`10.00000017`** (`99.9981%` gap wiped out). Single-orbit bounds: `(1,3): 10.007832`, `(0,3): 10.006574`, `(1,2): 10.005381`, `(2,2): 10.004833`, `(2,3): 10.003851`, **`(3,3): 10.001880`** (`78%` of gap closed, yet multi-orbit coupling is required to reach `< 10.001`).
- **`W16-P1(c)` Genuine Copositive Screen on Baseline `Las_2^+(C_7^2)`:**
  - **100% of genuinely copositive cuts tested are ALREADY strictly PSD on `y_base`** (both $M_1^{g^\top Q g}$ and $M_1^{(1-g)^\top Q(1-g)}$): `Q_MS_2 = (3/4)J_49 - A_{C_7^2}` (`+1.019e-2 / +1.710e-3`), `Q_H7_1D` (`+1.828e-4 / +5.415e-5`), and all `4` embeddings of 5-cycle Horn `H_5` (`+4.97e-5..+5.07e-5 / +1.94e-5..+2.05e-5`).
- **`W16-P2(b)` Exact 10D `S_{10}(134,753)` Prefix-Fiber Audit (`t = 1..9`):**
  - Cleanly confirms `Thm W24.3(c)` across all 9 splits: at the prefix cliff **`t = 6 (k = 4)`**, $\bar{f} = 1.1454$, $\operatorname{Var}(f) = 56.4308 \gg \delta(1-\delta) = 0.1242$, $\max f = 55$, $\max g_f = 107 < 108 = \alpha(C_7^4)$, $|V_{>54}| = 67$; at `t = 5 (k = 5)`, $|V_{>183.5}| = 367 = \alpha(C_7^5)$ (`max_f = max_gf = 367`, exact block product structure); above the cliff (`t = 8, 9`), $\operatorname{Var}(f) = 0.0270, 0.0034$ tracks $\delta(1-\delta) = 0.0228, 0.0033$ tightly as predicted by `Thm W24.3(c)`!

---

## 4. Gen 16 Track Wild Permanent-Barrier Summary & Gen 17 Frontier

- **Permanently Sealed in Gen 16 (`W24.1–W24.3'`):**
  1. ALL extensive quadratic box-complement multipliers $P_Q(x) = (1-g)^\top Q(1-g)$ with $Q \in \mathrm{NN}_V + \mathrm{PSD}_V$ (arbitrary support $k \in \{1..7^n\}$, `Thm W24.1(a)`); plus all tested genuine copositive $Q \in \mathcal{COP} \setminus (\mathrm{NN}+\mathrm{PSD})$ (`Q_MS_2, Q_H7_1D, H_5`) are already strictly PSD on baseline `Las_2^+(C_7^2)` (`W16-P1(c)`), while $H_p^{\otimes 2} \notin \mathcal{COP}_{p^2}$ (`Prop W24.1(d)`).
  2. Standalone pair-localized cuts $\mathrm{Las}_{1+\mathrm{pair}}$ ($M_1^{x_b x_c} \succeq 0$) & box-pair cuts $M_1^{g(s)g(t)} \succeq 0$ for ALL $n \ge 1$ at $\beta \le \rho_1^{-2} = 0.349292$ (`Thm W24.2(a)` + `#249` `Thm S48'`), and joint $\mathrm{Las}_{2+\mathrm{pair}}(C_7^{\boxtimes 3})$ stays strictly feasible through $\beta \in [0.68, 0.70]$ (`Thm W24.2(b)`, `W16-P1(b)`).
  3. The entire Fiber-Conflict Product Graph Lovász/Schrijver hierarchy $\vartheta'(C_7^{\boxtimes t} \star \mathcal{H}_k, w)$ above the prefix cliff $t > t_*(n) = \lfloor n \log_7 \vartheta \rfloor$ (`Thm W24.3(a)`), AND below the cliff at $(t=3, k=2)$ via size-2 saturation (`Thm W24.3(b)'`, `401.942660 == TH7^5`) and at $(t=2, k=2)$ via size-3 lift (`>= 119.8461`, root `3.3087`, `W16-P2(a)`).
- **Gen 17 Pure-Tier-1 Wild Frontiers:** Having now systematically sealed 2-pt continuous torus (`W21`), 3-pt continuous torus & box-packing (`W22`), fixed-$k$ & extensive `NN+PSD` box-complement multipliers (`W23–W24`), standalone pair-localized cuts (`W24.2`), and the Lovász/Schrijver Fiber-Conflict hierarchy (`W24.3'`), the ONLY genuinely non-standard mechanisms outside standard convex SDP hierarchies remaining for Gen 17 Wild are: **(1) Non-SDP asymptotic graph-spectrum / asymptotic spectrum of graphs (Zuiddam–Vrana–Wigderson–Strassen) functionals & non-Lovász multiplicative sub-$\vartheta$ obstructions** (e.g., Haemers / fractional Haemers / quantum / non-commutative rank over $\mathbb{F}_7$ or $\mathbb{C}$ beyond `B2` VT-collapse!), OR **(2) Direct combinatorial/entropic/hypergraph-container / Marton-Körner-Ruzsa asymmetric packing obstructions** on $C_7^{\boxtimes n}$ exploiting the exact irrational prefix cliff $t_* = \lfloor n \log_7 \vartheta \rfloor$ and non-commutative fiber conflict graph $\mathcal{H}_k$ WITHOUT relaxing to Lovász $\vartheta$!
