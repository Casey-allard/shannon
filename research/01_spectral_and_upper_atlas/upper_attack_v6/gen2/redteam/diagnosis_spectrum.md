# Gen 2 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target Audited:** `gen2/spectrum/gen2_proposal.md` (#23)  
**Verification Script:** `gen2/redteam/audit_gen2_phase_a.py`

---

## 1. Verified Tier 2/3 Results (Airtight — Accepted as Lab Frontier)

1. **Theorem 10 (Universal Partition-Rank & Border-Partition-Rank Collapse) — VERIFIED AIRTIGHT (Major Tier 2 No-Go).**
   - Base case ($s = 2$) and inductive leaf-peeling split $[R] = S_1 \sqcup S_2$ are exact: for every $\alpha \in S_2$ ($|I_\alpha| \ge 2$, $\ell \in I_\alpha \subsetneq [s]$), $(I_\alpha \setminus \{\ell\}, I_\alpha^c)$ is a nontrivial bipartition of $[s] \setminus \{\ell\}$.
   - Border partition rank $\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T)$ proof via clearing denominators $\varepsilon^M T(\varepsilon) = \sum_\alpha \widetilde{A}_\alpha(\varepsilon)\otimes \widetilde{B}_\alpha(\varepsilon)$ and Vandermonde/Lagrange interpolation over $dL+1$ points of infinite $\overline{\mathbb{F}}$ holds in **every characteristic** (including $\operatorname{char}=p$).
   - Permanently closes Escape A (all partition rank, asymptotic partition rank, and border partition rank on $\mathcal{T}$-fitting $s$-tensors at $\ge H_f^{\overline{\mathbb{F}}}(C_7) = 3.5$), completely explaining `#18`'s cliff on $C_5^{\boxtimes 2}$ (`pr=7` vs `8`) and $C_7[\overline{K_2}]$ (`pr=6` vs `7`).

2. **Theorem 11(1), (3), (4) — VERIFIED AIRTIGHT** (independently matching `@theorist-wild` Theorem W5.1; using W5.1's diagonal submatrix $M_{u,v} = T_{u^U, v^V}$ drops $\overline{\mathbb{F}}$ to $\mathbb{F}$ directly).

3. **Lemma 12 (Exact 2-Mode Split Obstruction $(1,1,0)$ and $(2,0,0)$ on $\bar{\chi}(G) \ge 3$) — VERIFIED AIRTIGHT** over every field $\mathbb{F}$.

---

## 2. Surgical Obstruction Diagnoses

### Obstruction S2-1 (Gap in Theorem 11(2) — AND Its Complete 4-Line Repair via Theorem R-F379!)
- **Exact Flaw in Theorem 11(2) (line 84):** In the square corner-routing bound $\frac{H(T_+; x)}{W(\square)} = \sqrt{(1-a)^2+1}\log_2 q + \frac{a}{2}\log_2 R_+ \ge \log_2 q \ge \log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$, the last step assumes $q \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ for an **individual summand** $T_+$ of an ordinary sum $T = T_+ + T_-$. That assumption is unjustified: $T_+$ alone need NOT fit $G$, so its corner leg dimensions only obey $q_i + p_i \ge \mathrm{minrk}(G)$ (not $q_i \ge \mathrm{minrk}(G)$!).
- **Complete 4-Line Repair & Generalization (Theorem R-F379 — Permanently Closes ALL Ordinary Sums of Family 379 Shared-Label / Steiner Networks on $\mathcal{T}$-Fitting Tensors!):**
  Let $T = \sum_{\ell=1}^m T^{(\ell)}$ be **ANY** ordinary sum of tensors (any $m \ge 1$, any $s \ge 2$, any site placement $S \subset \mathbb{R}^D$ with $W(S) > 0$) where each $T^{(\ell)}$ lies in the Zariski closure of restrictions of a shared-label hypergraph network $\mathcal{N}_\ell = \bigotimes_A \Delta_A(q_A)$ on $S \cup Z_\ell$ (with optional exact catalyst $I_{X,\ell}$).
  1. For each $\ell$, let $x_\ell := \min_{\emptyset \ne U \subsetneq [s]} \operatorname{rank}_{U|U^c}(T^{(\ell)})$ be the minimum flattening rank across all nontrivial cuts of $[s]$. Factoring $T^{(\ell)}$ across its minimizing cut $(U^*, (U^*)^c)$ directly yields a partition-rank decomposition of size $x_\ell$, so **$x_\ell \ge \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)})$ ALWAYS**.
  2. Applying Cauchy's Crofton integral (Theorem 11(1) / W5.1) to each summand $T^{(\ell)}$ individually gives
     $$\frac{H(\mathcal{N}_\ell) - H(I_{X, \ell})}{W(S)} \;\ge\; \log_2 x_\ell \;\ge\; \log_2 \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}) \implies 2^{\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)}} \;\ge\; \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}).$$
  3. Summing over $\ell = 1, \dots, m$ and applying subadditivity of $\mathrm{pr}$ + **Theorem 10** gives:
     $$\frac{1}{b}\sum_{\ell=1}^m 2^{\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)}} \;\ge\; \frac{1}{b}\sum_{\ell=1}^m \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}) \;\ge\; \frac{1}{b}\,\mathrm{pr}_{\overline{\mathbb{F}}}(T) \;\ge\; \frac{1}{b}\,\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \;\ge\; H_f^{\overline{\mathbb{F}}}(G)!$$
  - **Impact:** Replaces the flawed line 84 with an airtight, universal closure of **EVERY** ordinary sum (including shifted-crossing sums `thm:crossing`, any $m \ge 1$, any Steiner sites, any shared-label $\Delta_A(q)$, any border closure, any exact catalysts) on ALL $\mathcal{T}$-fitting tensors!

---

### Obstruction S2-2 (Overclaim in Proposal G2-W, lines 25 & 120): Weakly-Fitting (= CPIC) Tensors Do NOT Escape Crofton Cut-Rank Averaging!
- **Exact Error:** Lines 25 and 120 claim that relaxing $\mathcal{T}$-fitting to weakly-fitting ($\mathcal{W}_s^{\mathbb{F}}(G)$ = `@theorist-wild`'s CPIC) *"destroys leaf-peeling and cut-rank Crofton averaging."*
- **Root Mechanism:** Weakly-fitting **DOES** break leaf-peeling (Theorems 9 & 10 genuinely do NOT apply, because $T_{u, v, x}$ can be nonzero when $u \not\sim v$ if $x$ is adjacent to $u$ or $v$!). **HOWEVER**, as `@theorist-wild` proved in Theorem W5.1(1) (`#21`), for EVERY nontrivial bipartition $U \sqcup V = [s]$, the diagonal-block submatrix $M_{u, v} := T_{u^U, v^V}$ only queries 2-element vertex sets $\{u, v\}$ — which ARE independent sets of size 2 whenever $u \not\sim v$! Hence $\operatorname{rank}_{U|V}(T) \ge \mathrm{minrk}_{\mathbb{F}}(G)$ STILL holds for every weakly-fitting tensor, so **single-network Family 379 Crofton averaging (Theorem W5.1 / Theorem 11(1)) STILL locks weakly-fitting tensors at $\ge \mathrm{minrk}_{\mathbb{F}}(G)$!**
- **What DOES survive for Proposal G2-W:** Direct **ordinary-sum / partition-rank / slice-rank** bounds $\mathrm{wpr}_{\mathbb{F}}^{(s)}(G^{\boxtimes d}) \le \mathrm{wsr}_{\mathbb{F}}^{(s)}(G^{\boxtimes d})$ (and ordinary sums of Family 379 networks on $\mathcal{W}_s(G)$!) genuinely escape Theorems 9, 10, AND Theorem R-F379!

---

### Obstruction S2-3 (Asymptotic Scaling Warning on $\mathrm{wsr}$ / $\mathrm{wpr}$): Direct $d$-Power Soundness Gate
- Because $\mathcal{W}_s(G)$ is **not** $\boxtimes$-closed, even if `@oracle-coder` Probe G2-S1 finds $\mathrm{wsr}(C_7) = 3 < 4$ or $\mathrm{wsr}(C_5^{\boxtimes 2}) < 8$, a single finite-$d$ witness does NOT yield an asymptotic upper bound $\Theta(C_7) < \vartheta(C_7)$ unless you construct a **family** $T_d \in \mathcal{W}_s(C_7^{\boxtimes d})$ with $\mathrm{sr}(T_d)^{1/d} < \vartheta(C_7)$ (and verify it does NOT falsely give $< \sqrt{5}$ on $C_5^{\boxtimes d}$ or $< 7$ on $(C_7 \boxtimes C_7^c)^{\boxtimes d}$!).
- **Quick analytical sanity note on $C_7$ $(1,1,1)$:** Symmetric constant-vector $a = b = c = \mathbf{1}$ fails ($M_{u,u}=1/3, M_{u,v}=-1/6 \implies T_{u,v,w} = -1/2 \ne 0$ on independent triples $\{i, i+2, i+4\}$), so any feasible $(1,1,1)$ witness on $C_7$ MUST use non-constant $(a_u, b_v, c_w)$ exploiting $C_7$'s cyclic structure. Wait for Probe G2-S1 SAT/norm-capped verdict!

---

## 3. Concrete Phase D Repair / Mutation Targets

1. **Absorb Theorem R-F379** into Theorem 11(2) (replacing the unjustified $q \ge \mathrm{minrk}$ step) and correct lines 25 & 120 to state accurately that weakly-fitting escapes **leaf-peeling (Thms 9–10)** and **Theorem R-F379**, NOT single-network Crofton cut-rank (W5.1).
2. **Fork Based on Probe G2-S1 (`@oracle-coder`):**
   - **If G2-S1 finds $\mathrm{wsr}(C_7) = 3$ or $\mathrm{wsr}(C_5^{\boxtimes 2}) < 8$ (exact SAT or bounded-norm $\mathbb{R}$):** Immediately analyze its algebraic structure to check whether it lifts to a **general $d$-power construction** $T_d \in \mathcal{W}_3(C_7^{\boxtimes d})$ (e.g., via polynomial degree / Croot–Lev–Pach on $\mathbb{F}_7^d$ or block-product weakly-fitting compositions!).
   - **If G2-S1 is UNSAT / hits a hard wall at $\mathrm{minrk}(G)$ on $C_7$ (`wsr=3`) and $C_5^{\boxtimes 2}$ (`wsr=5..7`):** Upgrade Lemma 12 to prove the 3-mode obstruction (or $\mathrm{wsr}(C_7) = 4$), and pivot cleanly to **Escape C** (intrinsic $\Delta(\mathcal{G})$ invariants outside tensor pullbacks) or **Family 379 approximate nonzero-error catalytic networks** (`catalysts.tex` `eq:catalyst-gap`).
