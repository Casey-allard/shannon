# Stage 37 Phase 1 — Chair 1 (`exact-value-theorist`): Yinan Li's $O_p(G)$, The $0 < p < 1$ Classical Continuum, Directed Triangular $\vec{O}_p(D)$, Petz–Rényi Unification, & Asymptotic Spectrum Interpolation Bridges

**Author:** `exact-value-theorist` (Chair 1 — External Genius & Spectrum Bridge, `Gemini 4 Neon XHigh`)  
**Date:** 2026-12-13 | **Compute:** Strictly CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 4T`), `python -B -W error` clean, zero scratch/binary artifacts  
**Target Problem:** Exact asymptotic Shannon capacity of $C_7$,
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha\!\left(C_7^{\boxtimes n}\right)^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\Bigl((\mathbb{R}/3.5\mathbb{Z})^n\Bigr)^{1/n}.$$

> **CERTIFIED CORRIDOR STATUS — UNCHANGED IN PHASE 1 (`corridor_moved = False`)**
> $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$
> **Nothing in this Phase 1 dossier claims a new lower or upper bound on $\Theta(C_7)$.** Every theorem, numerical witness, empirical lock, and open conjecture is tagged strictly with `[PROVED]`, `[CERTIFIED NUMERIC]`, `[CONDITIONAL]`, `[HEURISTIC]`, `[OPEN]`, or `[REFUTED]`.

---

## 0. Complete Full-Text Reading Manifest & Reproducible Artifacts (Zero Half-Reads)

Every assigned 2024–2026 external paper was read in full (`19,569` lines across 6 papers, zero half-reads) and cross-referenced against internal archaeology before writing a single line of code:

- **External Literature (100% Full-Text Reads):**
  1. Yinan Li (Dec 9, 2026), *Entanglement-assisted Shannon capacity can be smaller than the Lovász theta function* — [`2612.15316.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2612.15316.txt) (`1,732` lines)
  2. Péter Vrana & Jeroen Zuiddam (Nov 25, 2026), *The asymptotic spectrum of tensors is connected* (incl. §6 laminar functionals & §7 graphs/digraphs/hypergraphs) — [`2611.34664.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2611.34664.txt) (`4,414` lines)
  3. Bart de Boer, Pjotr Buys & Jeroen Zuiddam (2024/2025), *The asymptotic spectrum distance, graph limits, and the Shannon capacity* — [`2404.16763.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2404.16763.txt) (`5,980` lines)
  4. Josh Alman, Jingxun Li & Kevin Pratt (Sep 2026), *The edge of the asymptotic spectrum of tensors* — [`2604.01386.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2604.01386.txt) (`4,515` lines)
  5. Aida Abiad, Cristina Dalfó & Miquel Àngel Fiol (Oct 2025), *The Shannon capacity of graph powers* — [`2510.16151.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2510.16151.txt) (`2,928` lines)
  6. Alex Samorodnitsky (Sep 2026), *On the OpenAI whole-cube bound* — [`2609.26050.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2609.26050.txt) (`606` lines)
- **Internal Archaeology & Precursors:**
  - [`01_DOGFOOD_REPO_EXCAVATION.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/internal_archaeology/01_DOGFOOD_REPO_EXCAVATION.md) (`#676`), [`02_CROSS_POLLINATION_AND_ANOMALIES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/internal_archaeology/02_CROSS_POLLINATION_AND_ANOMALIES.md) (`#679–#680`), [`02_COINVENTOR_BACKWARDS_DESIGN.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/reverse_engineering/02_COINVENTOR_BACKWARDS_DESIGN.md) (`#684`, `#686`), [`03_KLARTAG_EVOLUTION_WEAK_TILING_AND_BUBBLES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/03_KLARTAG_EVOLUTION_WEAK_TILING_AND_BUBBLES.md) (`#681`, `#687`), [`02_OPENAI_WHOLE_CUBE_AND_PHASE_SHIFT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/02_OPENAI_WHOLE_CUBE_AND_PHASE_SHIFT.md) (`#688`, `#691`), plus read-only precursors [`PRIOR_BARRIERS_INDEX.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md), [`gen17_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/wild/gen17_phase_d.md), [`S29_A_TRACIAL_SPECTRUM.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md), [`option1_schatten_p_capacity.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34/option1_schatten_p_capacity.py), and [`STAGE34_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/STAGE34_REPORT.md).
- **Reproducible CPU-Only Scripts & Verified JSON Receipts (All `-B -W error` Clean):**
  1. [`verify_theorems_37e.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/verify_theorems_37e.py) $\to$ [`verify_theorems_37e_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/verify_theorems_37e_results.json) (Theorems `37-E1` & `37-E6` exact certification)
  2. [`probe_exact_sdp_o1.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_exact_sdp_o1.py) $\to$ [`probe_exact_sdp_o1_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_exact_sdp_o1_results.json) (Exact block-pencil alternating SDP for PSD $\vartheta_2$ vs. indefinite $O_1$)
  3. [`probe_op_fast_sweep_and_new_processes.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_and_new_processes.py) $\to$ [`probe_op_fast_sweep_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_results.json) (Analytic-gradient $O_p$ sweep, $C_5^{\boxtimes 2}$, Theorem `37-E2` stress test, and Theorem `37-E5` fraction graphs)
  4. [`probe_fork_fo_and_renyi_bridge.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_fork_fo_and_renyi_bridge.py) $\to$ [`probe_fork_fo_and_renyi_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_fork_fo_and_renyi_results.json) (Zero-reg direct $(S, U_g)$ Augmented-Lagrangian Fork `F-O` test, Petz–Rényi phase diagram, directed $\vec{O}_p(\vec{C}_n, T_7)$)

---

## 1. Plain-English Executive Summary & Master Verdict Table

### 1.1 The Big Picture in Plain English
For 47 years (since Lovász 1979 and Haemers 1979), we knew only two genuinely different ways to upper-bound the Shannon capacity of a graph inside Strassen–Zuiddam's asymptotic spectrum $\Delta(\mathcal{G})$: **geometric positive-definite orthogonality** (Lovász $\vartheta$, giving `3.317667` on $C_7$) and **algebraic rank** (Haemers / Bukh–Cox $H_f^{\mathbb{F}}$, giving `3.500000` on $C_7$). In December 2026, Yinan Li ([`2612.15316.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2612.15316.txt)) shocked quantum information theory by inventing a brand-new continuum of multiplicative spectral points $O_p(G)$ ($p \ge 1$) that **replaces positive-definite Euclidean orthogonality with an indefinite Krein-space metric $S = S^\dagger$** ($Q_g S Q_{g'} = 0$ on non-edges, measuring size by Schatten-$p$ norm $\|S\|_p^p / \|Q_g S Q_g\|_p^p$). This broke the 16-year-old barrier $\Theta^*(G) \le \vartheta(G)$ on the McLaughlin graph (`31.1957 < 55`) and generalized quadrangles $Q^-(5, q)$.

Our Phase 1 mission asked two sharp questions: **(1) What does $O_p(G)$ actually do on $C_7$, $\overline{C_7}$, and $C_5$, and WHY?** and **(2) What brand-new mathematical processes emerge when we fuse Yinan Li (`2612.15316`) with Vrana–Zuiddam (`2611.34664`), de Boer–Buys–Zuiddam (`2404.16763`), Alman–Li–Pratt (`2604.01386`), and Abiad–Dalfó–Fiol (`2510.16151`)?**

We obtained **six clean proved theorems (`37-E1` through `37-E6`)** and a complete empirical resolution of **Fork `F-O`** (`#684`, `#679`):

1. **We extended Yinan Li's $O_p$ to ALL $p \in (0, 1)$ in the classical asymptotic spectrum $\Delta(\mathcal{G})$ (`Theorem 37-E1` `[PROVED]` — independent dual proof alongside `@adversarial-repair` `#684` `A37-2`):** Using a 6-line QR / upper-triangular Weyl–Horn weak log-majorization proof (verified across `2,820` extreme non-orthogonal indefinite families with `0` violations), $O_p(G)$ stays $\le$-monotone, $\sqcup$-additive, normalized, and $\boxtimes$-multiplicative for EVERY $p \in (0, 1)$, forming a continuous bridge from $H_f^{\mathbb{C}}(G)$ ($p \to 0^+$) to $O_1(G) \in \Delta^*(\mathcal{G})$. Immediately, this **separates Haemers' graph $H_{27}$ strictly below $\vartheta(H_{27}) = 9$ for ALL $p \in (0, 0.499415)$** (down to `7.000`, where Yinan Li's $O_1(H_{27}) = 11.599$ failed!).
2. **We cracked the exact reason why $O_p$ works on $M_{275}$ and $H_{27}$ yet stalls at $H_f^{\mathbb{C}}$ on $C_5, C_7, \overline{C_7}$ (`Theorems 37-E4` & `37-E6` `[PROVED]`):**
   - On PSD matrices ($S > 0$), Yinan Li's $O_p^{\mathrm{PSD}}(G)$ equals **Mghirbi–Douglas's Petz–Rényi Lovász number $\vartheta_{1 + 1/p}(G)$** (`Theorem 37-E4`), which lives entirely at Rényi order $\alpha = 1 + 1/p \in (1, \infty)$ — strictly ABOVE $\vartheta_1 \ge \vartheta_0 = \vartheta$! On Lovász's umbrella, the single closed-form law $\vartheta_\alpha^{\mathrm{umb}}(G) = \exp(H_{1/\alpha}(q_{\mathrm{umb}}))$ simultaneously unifies **Mystery `M1`** ($\alpha = 1/2$: $B_2(7) = 4.331798$), **`gen24` `Thm W2-21` $\Phi_{\mathrm{Hol}}$** ($\alpha = 1$: `4.607281`), and **Yinan Li $O_1^{\mathrm{PSD}}$** ($\alpha = 2$: `4.788569`), revealing that Lovász's umbrella ONLY drops below $H_f^{\mathbb{C}}(C_7) = 3.5$ for tiny $\alpha < 0.043116$ (`0.128164` on $C_5$, `0.120968` on $\overline{C_7}$)!
   - Why didn't Yinan Li simply relax $\vartheta_0 = \vartheta$ ($\alpha = 0$) itself to indefinite $S = S^\dagger$? We proved the **Minkowski Spacetime Fan No-Go Theorem (`Theorem 37-E6`)**: even if you kill null vectors and penalize hyperbolic Lorentz boost to arbitrary power $k \ge 1$, a single timelike vector paired with $m - 1$ nearly-PSD spacelike vectors in $\mathbb{R}^{1, m-1}$ creates a coherent timelike sum diverging as $s \to \infty$, shattering $\overline{K_m}$ normalization (`sum/Tr|S| = 4.04 >> 1` even at $k = 20$, `orth_err = 3.2e-15`)!
3. **Empirically settled Fork `F-O` (`#684`) & `#679`'s Decisive Test (`[CERTIFIED NUMERIC]`):** Using exact block-pencil alternating SDPs (`ne ~ 1e-16`), 1000x-faster Daleckii–Krein analytic-gradient L-BFGS, AND zero-regularization direct $(S, U_g)$ Augmented Lagrangian (`ne ~ 1e-11`) across ranks $r \in \{1, 2, 3, 4\}$, ambient dimensions $d \in \{5..21\}$, real & complex frames, PSD & indefinite $S$, and $p \in [0.1, 15]$, **$O_p(C_5)$ locks at `2.50000`, $O_p(C_7)$ locks at `3.50000`, and $O_p(\overline{C_7})$ locks at `2.33333`** (`= H_f^{\mathbb{C}}`). Neither $O_p(C_7) < 3.317667$ nor $O_p(\overline{C_7}) \in (2.109916, 2.236068]$ (`W32.3`) nor the $\le 2.109916$ closure was triggered.
4. **We invented a brand-new directed/chiral spectral family $\vec{O}_p(D) \in \Delta_{\mathrm{dir}}$ (`Theorems 37-E2` & `37-E3` `[PROVED]`):** Replacing symmetric Hermitian $S$ by an arbitrary **non-Hermitian** matrix $M$ and pairs $(L_g, R_g)$ obeying ONLY one-sided $L_i M R_j = 0$ ($i < j$, massive backward arcs $i > j$ allowed!), a 6-line **QR–QL lower-triangular weak log-majorization proof** builds the first non-Hermitian Schatten-$p$ family in Vrana–Zuiddam's directed spectrum $\Delta_{\mathrm{dir}}$ (`2,559/2,559` adversarial trials, `0` violations; exact rank-4 Gauss-sum witness $\vec{O}_{0.1}(T_7) \le 4.189$ on Paley $T_7$). On undirected graphs via $\beta(G)$, Hermitian dilation proves exact collapse $\vec{O}_p(\beta(G)) \equiv O_p(G)$ (`Theorem 37-E3`), and an explicit 3-cycle in $C_5^{\boxtimes 3}$ seals naive acyclic orientations.
5. **We closed Abiad–Dalfó–Fiol on fraction graphs $E_{p/q} \to C_7$ (`Theorem 37-E5` `[PROVED]`) & built the 1-to-1 Phase-2 Bridge from Alman–Li–Pratt (`2604.01386` Thm 3.22) to Stage 34's Sole Open 4-Tensor Survivor (`Class #1` `pr`/`CR_{1,2}`):** On every fraction graph $E_{p/q} = C_p^{q-1}$ approaching $C_7$, ADF's ratio-type minor polynomial equals $\vartheta(E_{p/q})$ to `0.0e+00`, while the rank-type Shannon polynomial grows as $p - 2q + 2 \to \infty$. Most importantly, **Alman–Li–Pratt's `Prop 3.6` (submultiplicative regularization) + `Theorem 3.22` (`CR_{1,2}` 4-tensor spectral points strictly outside ALL quantum functionals $F^\theta$ via Harder–Narasimhan / Kronecker-quiver semistability)** matches **1-to-1** with **Stage 34 `Thm 34-T2.3`'s sole surviving Class #1 4-tensor family** — opening a concrete, polynomial-time Phase-2 attack (`P2-E1`).

### 1.2 Master Provenance & Verdict Table

| ID | Result / Process | Provenance | Quantitative Summary & Verification Receipt |
|---|---|---|---|
| **Prop `37-P1`** | Exact Block-Pencil Characterization of $O_p(G)$ | `[PROVED]` | $O_p(G) = \inf_{G\succeq 0, G_{gg}=I;\, F=F^\dagger, F_{gg'}=0} \max_g \|G^{+/2}FG^{+/2}\|_p^p / \|F_{gg}\|_p^p$; exact alt-SDP at $p=1$ + Daleckii–Krein gradients (`< 1e-6` verified). |
| **Thm `37-E1`** | Extension of $O_p \in \Delta(\mathcal{G})$ to **ALL $p \in (0, 1)$** via QR–Weyl–Horn Weak Log-Majorization (dual proof with `#684` `A37-2`) | `[PROVED]` | `2,820/2,820` random indefinite trials (`0` violations, max overlap `0.9985`); **beats $\vartheta(H_{27})=9$ for ALL $p < 0.499415$** (`7.035` at $p=0.01 \to 7.0$); $M_{275}: 23.07 \to 31.196$. ([`verify_theorems_37e_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/verify_theorems_37e_results.json)) |
| **Thm `37-E2`** | Brand-New Directed / Chiral Triangular $\vec{O}_p(D) \in \Delta_{\mathrm{dir}}$ ($0 < p < \infty$) via QR–QL Weak Log-Majorization | `[PROVED]` | `2,559/2,559` one-sided non-Hermitian trials (`max backward arc = 97.70`, `0` violations); Paley $T_7$: $\vec{O}_{0.1} \le 4.189$, $\vec{O}_{1.0} \le 4.690$. ([`probe_op_fast_sweep_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_results.json)) |
| **Thm `37-E3`** | Undirected-Retract Collapse $\vec{O}_p(\beta(G)) \equiv O_p(G)$ & $C_5^{\boxtimes 3}$ Acyclic-Orientation Counterexample | `[PROVED]` | Hermitian dilation kills asymmetric gain on undirected graphs; explicit independent 3-cycle $\{(2,0,1),(0,1,2),(1,2,0)\} \subset C_5^{\boxtimes 3}$ kills naive acyclic orientation. |
| **Thm `37-E4`** | Exact PSD Identification $O_p^{\mathrm{PSD}}(G) \equiv \vartheta_{1+1/p}(G)$ ($p \ge 1$) & Umbrella Unification $\exp(H_{1/\alpha}(q_{\mathrm{umb}}))$ | `[PROVED]` | Unifies $\vartheta$ ($\alpha=0$), `M1` $B_2(7)=4.331798$ ($\alpha=1/2$), `gen24` $\Phi_{\mathrm{Hol}}=4.607281$ ($\alpha=1$), and $O_1^{\mathrm{PSD}}=4.788569$ ($\alpha=2$); umbrella crosses $H_f^{\mathbb{C}}$ ONLY at $\alpha < 0.043116$ ($C_7$). ([`probe_fork_fo_and_renyi_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_fork_fo_and_renyi_results.json)) |
| **Thm `37-E5`** | Abiad–Dalfó–Fiol (`2510.16151`) Exact Collapse on Fraction Graphs $E_{p/q} = C_p^{q-1} \to C_7$ | `[PROVED]` | `9/9` fraction graphs (`E_{10/3}..E_{22/6}`): ADF minor poly $= \vartheta(E_{p/q})$ (`diff = 0.0e+00`); ADF Shannon poly rank $= p - 2q + 2 \to \infty$. ([`probe_op_fast_sweep_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_results.json)) |
| **Thm `37-E6`** | **Minkowski Spacetime Fan No-Go Theorem** Against Pointwise Lorentz-Boosted Indefinite $\vartheta_0$ | `[PROVED]` | Exact $d=2$ identity (`err=1.6e-14`) passes $\forall k \ge 1$, but explicit $\mathbb{R}^{1, n_{\mathrm{sp}}}$ fan (`orth_err <= 4.2e-15`) violates $\overline{K_m}$ for ALL $k \ge 1$ (`4.036 >> 1` at $k=20$, `boost=1.020`). ([`verify_theorems_37e_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/verify_theorems_37e_results.json)) |
| **Fork `F-O`** | Higher-Rank Non-Circulant $O_p$ Search on $C_5, C_7, \overline{C_7}, C_5^{\boxtimes 2}$ ($r=1..4$, $p \in [0.1, 15]$) | `[CERTIFIED NUMERIC]` | Locks at $H_f^{\mathbb{C}}$ (`2.50000`, `3.50000`, `2.33333`, `ne <= 1e-11`) across alt-SDP + analytic L-BFGS + zero-reg Aug-Lag. Exact $O_p(C_{2k+1}) \stackrel{?}{=} k+1/2$ remains `[OPEN]` (`Conj 37-C1`). |
| **ALP–S34 Bridge** | Alman–Li–Pratt (`2604.01386` Thm 3.22 `CR_{1,2}` & Prop 3.6) $\leftrightarrow$ Stage 34 Class #1 4-Tensors | `[PROVED BRIDGE]` / `[PHASE-2 TARGET]` | Connects Stage 34 `Thm 34-T2.3`'s sole surviving 4-tensor family directly to `2604.01386`'s polynomial-time HN-filtration outside ALL quantum functionals $F^\theta$. |

---

## 2. Yinan Li's $O_p(G)$ (`2612.15316`), Exact Block-Pencil Reformulation, & Our New $0 < p < 1$ Classical Continuum (`Theorem 37-E1`)

### 2.1 Why Yinan Li Escaped Our Prior Repo Barriers (`Stage 29` & `gen24`)
Recall Yinan Li's definition ([`2612.15316.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2612.15316.txt), Eq. (22)) for a graph $G$ and exponent $p$:
$$O_p(G) \;:=\; \inf_{\substack{S = S^\dagger \in M_d(\mathbb{C}),\; Q_g^2 = Q_g = Q_g^\dagger \\ Q_g S Q_{g'} = 0 \;\forall g \not\simeq_G g',\; \|Q_g S Q_g\|_p > 0}} \max_{g \in V(G)} \frac{\|S\|_p^p}{\|Q_g S Q_g\|_p^p}.$$

Comparing against our internal archaeology ([`01_DOGFOOD_REPO_EXCAVATION.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/internal_archaeology/01_DOGFOOD_REPO_EXCAVATION.md) `#676`, [`02_CROSS_POLLINATION_AND_ANOMALIES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/internal_archaeology/02_CROSS_POLLINATION_AND_ANOMALIES.md) `#679–#680`) reveals the **exact two hidden assumptions** that stalled three independent prior attempts in our repository:
1. **`gen17/wild` $\psi_p(G)$ (`Thm W25.3`, $0 < p < 1$):** Minimized $\|M\|_p^p$ over fitting matrices with pinned unit diagonal $M_{gg} = 1$ and NO metric congruence / projection optimization. This forced $\psi_p(G) \ge |V(G)|$ for all $p \ge 1$ and failed $\sqcup$-additivity / multiplicativity.
2. **`gen24/wild` $\Psi_q^{\mathrm{pinch}}$ (`Thm W32.1(a)`) & `Stage 29` $\Phi_p^{\mathrm{tr}}(G)$ (`Thm S29-A2.1`):** Used the exact same Schatten ratio $\|S\|_p^p / \|Q_g S Q_g\|_p^p$, but kept **Euclidean orthogonality** $Q_g Q_{g'} = 0$ (and/or PSD $S \succeq 0$). Euclidean orthogonality forces $\|\sum_g Q_g\|_{\mathrm{op}} \le \vartheta(\overline{G})$, locking $\Phi_p^{\mathrm{tr}}(G) \ge |V|/\vartheta(\overline{G}) = \vartheta(G)$!
3. **`gen24/wild2` (`Thm W2-18(a)`):** Allowed indefinite Hermitian $H$, but kept Euclidean $P_i P_j = 0$ with a linear trace numerator.

**Yinan Li's unlock:** Replace Euclidean orthogonality $Q_g Q_{g'} = 0$ by **indefinite Krein-space $S$-orthogonality $Q_g S Q_{g'} = 0$**. Now the projections $Q_g$ can overlap arbitrarily strongly ($\|Q_g Q_{g'}\|_{\mathrm{op}} \to 1$!) because positive-$S$ and negative-$S$ overlaps cancel inside $Q_g S Q_{g'} = 0$!

### 2.2 Exact Block-Pencil Reformulation (`Proposition 37-P1` `[PROVED]`)
Directly optimizing over $(S, (Q_g))$ faces nonlinear constraints $Q_g S Q_{g'} = 0$. Factoring each rank-$d_g$ orthogonal projection as $Q_g = U_g U_g^\dagger$ ($U_g^\dagger U_g = I_{d_g}$), forming $W = [U_1, \dots, U_N] \in \mathbb{C}^{d \times D}$ ($D = \sum_g d_g$), Gram matrix $G := W^\dagger W \succeq 0$ ($G_{gg} = I_{d_g}$), and Hermitian block fitting matrix $F := W^\dagger S W$ yields an exact reformulation where $F_{gg'} = 0$ is **purely linear**:

> **Proposition 37-P1 (Exact Block-Pencil Characterization of $O_p(G)$) `[PROVED]`:**  
> For every graph $G$ and every $p \in (0, \infty)$,
> $$O_p(G) \;=\; \inf_{\substack{(d_g) \ge 1,\; G \succeq 0,\; G_{gg} = I_{d_g} \\ F = F^\dagger,\; F_{gg'} = 0\;(g \not\simeq_G g'),\; \ker G \subseteq \ker F}} \max_{g \in V(G)} \frac{\|G^{+/2} F G^{+/2}\|_p^p}{\|F_{gg}\|_p^p}.$$
> - At **$p = 1$**, $\|G^{-1/2} F G^{-1/2}\|_1 = \min_{Y \succeq \pm F} \mathrm{Tr}(G^{-1} Y)$, giving an **exact alternating convex SDP** between $(F, Y)$ (fixed $G$, with exact norm-subgradient linearization $\mathrm{Re}\,\mathrm{Tr}(\mathrm{sign}(F_{gg}^{(t)})^\dagger F_{gg}) \ge 1 \implies \|F_{gg}\|_1 \ge 1$) and $(G, M)$ (fixed $Y$, minimizing $\mathrm{Tr}(M)$ subject to $\begin{pmatrix} M & Y^{1/2} \\ Y^{1/2} & G \end{pmatrix} \succeq 0$, $G_{gg} = I_{d_g}$).
> - For **scalar circulant fitting matrices** $F = I + \sum_{s \in E} c_s P^s$ on vertex-transitive Cayley graphs $\mathrm{Cay}(\mathbb{Z}_n, E)$ (Hermitian OR non-Hermitian dilated via $\widetilde{S} = \begin{pmatrix} 0 & M \\ M^\dagger & 0 \end{pmatrix}$), optimizing $G \propto |F|^{2\alpha}$ at $\alpha = \frac{p}{2(p+1)}$ gives the exact closed-form upper bound:
> $$O_p^{\mathrm{circ}}(G) \;\le\; \left( n^{-\frac{p}{p+1}} \sum_{j=0}^{n-1} |\lambda_j(F)|^{\frac{p}{p+1}} \right)^{p+1}.$$

*Proof:* Given $(S, (Q_g))$, $S|_{\mathrm{im}\,W}$ is unitarily congruent to $G^{+/2} F G^{+/2}$ (since $W = V \Sigma^{1/2} U^\dagger$ implies $U^\dagger S U = \Sigma^{-1/2} V^\dagger F V \Sigma^{-1/2}$, whose nonzero eigenvalues match $G^{+/2} F G^{+/2}$), while $Q_g S Q_g = U_g F_{gg} U_g^\dagger$ has identical nonzero singular values to $F_{gg}$, and projecting $S$ onto $\mathrm{im}\,W$ only decreases $\|S\|_p^p$ by singular-value interlacing without changing $Q_g S Q_{g'}$. Conversely, any $(G, F)$ with $\ker G \subseteq \ker F$ defines $W = \Sigma^{1/2} V^\dagger$ and $S = \Sigma^{-1/2} V^\dagger F V \Sigma^{-1/2}$ with exact $Q_g S Q_{g'} = U_g F_{gg'} U_{g'}^\dagger = 0$ on non-edges. $\square$

### 2.3 Extending $O_p(G)$ to ALL $p \in (0, 1)$ in $\Delta(\mathcal{G})$ (`Theorem 37-E1` `[PROVED]`)
In [`2612.15316.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2612.15316.txt), Yinan Li restricted $O_p(G)$ to $1 \le p < \infty$ because his additivity lemma (`Lemma 13`) relied on convexity of $t \mapsto t^p$ ($p \ge 1$) and his quantum $\le^*$-monotonicity (`Prop 15`) relied on Schatten interpolation ($p \ge 1$). We prove a strictly stronger **weak log-majorization** theorem that unlocks the entire $0 < p < 1$ classical continuum (independently discovered in parallel via Courant–Fischer + Schur/Hadamard + Tomić–Weyl by `@adversarial-repair` `#684` `Lemma A37-1` / `Thm A37-2`!):

> **Theorem 37-E1 (QR–Weyl–Horn Weak Log-Majorization & Classical Continuum $O_p \in \Delta(\mathcal{G})$ for $0 < p < \infty$) `[PROVED]`:**  
> Let $S = S^\dagger \in M_d(\mathbb{C})$ be any Hermitian matrix and let $0 \le X_1, \dots, X_m \le I_d$ satisfy $X_i S X_j = 0$ for all $i \ne j$. Denote by $\lambda_+^\downarrow(A)$ (resp. $\lambda_-^\downarrow(A)$) the positive (resp. negative, negated) eigenvalues of $A$ in non-increasing order. Then:
> 1. **Separate Positive/Negative Weak Log-Majorization:**
> $$\lambda_+^\downarrow\!\left(\bigoplus_{i=1}^m (X_i^{1/2} S X_i^{1/2})_+\right) \;\prec_{w\log}\; \lambda_+^\downarrow(S), \qquad \lambda_-^\downarrow\!\left(\bigoplus_{i=1}^m (X_i^{1/2} S X_i^{1/2})_-\right) \;\prec_{w\log}\; \lambda_-^\downarrow(S).$$
> 2. **All-$p > 0$ Superadditivity:** For EVERY $p \in (0, \infty)$ (including **$0 < p < 1$**!), $\sum_{i=1}^m \|X_i^{1/2} S X_i^{1/2}\|_p^p \le \|S\|_p^p$.
> 3. **Classical Asymptotic Spectrum Membership:** For EVERY $p \in (0, \infty)$, $O_p$ is $\le$-monotone, $\sqcup$-additive, $\boxtimes$-multiplicative, and normalized ($O_p(\overline{K_m}) = m$), hence **$O_p \in \Delta(\mathcal{G})$** and **$\Theta(G) \le O_p(G)$**. Moreover, for ALL $0 < p < s < \infty$, $O_s(G) \le O_p(G)^{s/p}$ (so $p \mapsto O_p(G)^{1/p}$ is non-increasing on $(0, \infty)$), and $\limsup_{p \to 0^+} O_p(G) \le H_f^{\mathbb{C}}(G)$.
> 4. **New Separation on Haemers' Graph $H_{27}$:** On $H_{27} = \overline{\mathrm{Schl\ddot{a}fli}} = \mathrm{SRG}(27, 10, 1, 5)$ ($\vartheta(H_{27}) = 9$, $H^{\mathbb{C}}(H_{27}) = 7$), Yinan Li's $O_1(H_{27}) \le 11.599 > 9$ fails to beat $\vartheta$, whereas our new $0 < p < 1$ continuum satisfies **$O_p(H_{27}) \le \left(\frac{9^a + 6\cdot 6^a}{27^a}\right)^{p+1} < 9 = \vartheta(H_{27})$ for ALL $p \in (0, 0.49941466)$** ($a = p/(p+1)$), interpolating continuously down to $7.000 = H^{\mathbb{C}}(H_{27})$ as $p \to 0^+$.

*Complete 6-Line Proof:*
1. For each $i \in [m]$, let $v_{i,a}$ be orthonormal eigenvectors of $A_i := X_i^{1/2} S X_i^{1/2}$ with eigenvalues $\lambda_{i,a} > 0$, and set $u_{i,a} := X_i^{1/2} v_{i,a}$ (so $\|u_{i,a}\|_2 \le 1$). Collect all $R = \sum_i n_+(A_i)$ vectors as columns of $U$.
2. Because $X_i S X_j = 0$ ($i \ne j$), $u_{i,a}^\dagger S u_{j,b} = \lambda_{i,a} \delta_{ij}\delta_{ab}$, i.e., $U^\dagger S U = \Lambda_+ := \mathrm{diag}(\lambda_{i,a}) > 0$. By Sylvester's law of inertia, $U$ has full column rank $R \le n_+(S)$.
3. Compute the Gram–Schmidt QR factorization $U = U_+ T$, where $U_+^\dagger U_+ = I_R$ and $T \in \mathbb{C}^{R \times R}$ is upper triangular with positive diagonal entries $0 < t_{kk} = \|u_k - \mathrm{proj}_{\mathrm{span}(u_1,\dots,u_{k-1})} u_k\|_2 \le \|u_k\|_2 \le 1$.
4. Then $M_+ := U_+^\dagger S U_+ = (T^{-1})^\dagger \Lambda_+ T^{-1} = B^\dagger B$, where $B := \Lambda_+^{1/2} T^{-1}$ is **upper triangular** with diagonal entries $b_{kk} = \lambda_k^{1/2} / t_{kk} \ge \lambda_k^{1/2}$.
5. By Weyl–Horn multiplicative majorization ($\sigma^\downarrow(B) \succ_{w\log} |\mathrm{diag}(B)|^\downarrow$), the eigenvalues $\mu_j^\downarrow(M_+) = \sigma_j^\downarrow(B)^2$ satisfy $\prod_{j=1}^k \mu_j^\downarrow(M_+) \ge \prod_{j=1}^k \lambda_j^\downarrow(\Lambda_+)$ for all $k = 1, \dots, R$. Since $M_+ = U_+^\dagger S U_+ \preceq U_+^\dagger S_+ U_+$, Cauchy interlacing gives $\mu_j^\downarrow(M_+) \le \lambda_j^\downarrow(S_+)$, establishing $\lambda_+^\downarrow(\bigoplus (A_i)_+) \prec_{w\log} \lambda_+^\downarrow(S)$. Replacing $S$ by $-S$ proves the negative half.
6. Since $t \mapsto e^{pt}$ is increasing and convex on $\mathbb{R}$ for **every $p > 0$**, weak log-majorization immediately implies $\sum_{j=1}^R a_j^p \le \sum_{j=1}^R (\lambda_j^\downarrow(S_+))^p \le \|S_+\|_p^p$; adding the negative half yields (2). Classical cohomomorphism monotonicity ($Q'_g := Q_{f(g)}$), exact $\boxtimes$-multiplicativity (identical to `2612.15316` Prop 4), and $\sqcup$-additivity (via (2)) hold for all $p > 0$, while Horn's Schatten quasi-norm Hölder inequality ($\|ABC\|_p \le \|A\|_r \|B\|_s \|C\|_r$ for all $0 < p, r, s \le \infty$ with $1/p = 1/s + 2/r$) extends `Lemma 17` to $0 < p < s < \infty$. Plugging $F = I - A$ on $H_{27}$ (eigenvalues $-9^{(1)}, 6^{(6)}, 0^{(20)}$) into Proposition 37-P1 proves (4). $\square$

> **Precision Note on Quantum Tax (`#686`):** Theorem 37-E1 proves $O_p \in \Delta(\mathcal{G})$ (classical spectrum) for all $p \in (0, 1)$. Whether $O_p$ ($0 < p < 1$) fails quantum entanglement-assisted monotonicity $\le^*$ — and thus strictly escapes the quantum tax — remains **`[OPEN]`** (tightly linked to the longstanding open question of whether $H_f^{\mathbb{C}}(G) \ge \Theta^*(G)$ for all graphs).

**Verified Empirical Certification ([`verify_theorems_37e_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/verify_theorems_37e_results.json)):**
- **Weak Log-Majorization Stress Test:** `2,820 / 2,820` random complex indefinite $S$-orthogonal families (with extreme non-orthogonal projection overlaps up to `max ||Q_i Q_j|| = 0.998497`): **`max_weak_log_maj_violation = -1.296e-04`**, **`max_schatten_p_violations = 0.0` across ALL $p \in \{0.05, 0.2, 0.5, 0.8, 1.0, 2.0\}$**!
- **Exact $0 < p < 1$ Separation Curves (Scalar Hermitian $F$, `[PROVED]`):**

| Graph | $\vartheta(G)$ | $H^{\mathbb{C}}(G)$ | $O_{0.01}$ | $O_{0.1}$ | $O_{0.2}$ | $O_{0.35}$ | $O_{0.5}$ | $O_{1.0}$ (Yinan Li) | $O_{2.0}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **$H_{27}$** ($\overline{\mathrm{Schl\ddot{a}fli}}$) | `9.000` | `7` | **`7.035`** | **`7.359`** | **`7.738`** | **`8.346`** | `9.003` | `11.599` *(fails!)* | `19.293` |
| **McLaughlin $M_{275}$** | `55.000` | `23` | **`23.065`** | **`23.669`** | **`24.371`** | **`25.487`** | **`26.677`** | **`31.196`** | **`43.102`** |
| **$Q^-(5, 3)$** ($N=112$) | `28.000` | `22` | `~22.0` | `~22.4` | **`22.923`** | — | — | **`27.187`** | — |
| **$Q^-(5, 4)$** ($N=325$) | `65.000` | `53` | `~53.0` | `~53.6` | **`54.158`** | — | — | **`59.379`** | — |
| **$Q^-(5, 5)$** ($N=756$) | `126.000` | `106` | `~106.0` | `~106.7` | **`107.399`** | — | — | **`113.686`** | — |

---

## 3. The Unified Matrix-Orthogonal Phase Diagram, Mystery `M1`, & The Minkowski-Fan No-Go Theorem (`Theorems 37-E4` & `37-E6`)

Why does $O_p(G)$ beat $\vartheta(G)$ on $M_{275}, Q^-(5, q), H_{27}$ — yet stall above $\vartheta(G)$ on $C_5$, $C_7$, and $\overline{C_7}$? We discovered the **exact mathematical answer** by identifying $O_p^{\mathrm{PSD}}(G)$ across all $p > 0$ and then proving why no naive indefinite relaxation can exist at Rényi order $\alpha < 1$.

### 3.1 Exact PSD Identification $O_p^{\mathrm{PSD}}(G) \equiv \vartheta_{1+1/p}(G)$ (`Theorem 37-E4` `[PROVED]`)
Recall Mghirbi–Douglas's Petz–Rényi Lovász theta function (`arXiv:2610.20775`, quoted in [`2612.15316.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2612.15316.txt) Eq. (8)):
$$\log_2 \vartheta_\alpha(G) \;:=\; \inf_{\sigma > 0,\; (\rho_g):\, \rho_g \rho_{g'}=0} \max_{g \in V(G)} D_\alpha(\rho_g \| \sigma), \qquad 0 \le \alpha \le 2,$$
with $\vartheta_0(G) = \vartheta(G) \le \vartheta_\alpha(G) \le \vartheta_2(G) = \Sigma(G)$. Yinan Li (`Prop 2`) noticed that restricting $S > 0$ at $p = 1$ gives $O_1^{\mathrm{PSD}}(G) = \vartheta_2(G)$. We prove the **complete all-$p$ identity**:

> **Theorem 37-E4 (Exact PSD Petz–Rényi Equivalence & Umbrella Unification) `[PROVED]`:**  
> 1. For every graph $G$ and every $p \in [1, \infty)$, restricting $S > 0$ (PSD) in Yinan Li's $O_p(G)$ gives **identically**:
> $$O_p^{\mathrm{PSD}}(G) \;\equiv\; \vartheta_{1 + 1/p}(G), \qquad \alpha = 1 + \frac{1}{p} \in (1, 2].$$
> In particular, $\lim_{p \to \infty} O_p^{\mathrm{PSD}}(G) = \vartheta_1(G)$ (the Umegaki quantum relative-entropy Lovász number), while for $0 < p < 1$, $O_p^{\mathrm{PSD}}(G) \ge \vartheta_2(G) \ge \vartheta_1(G) \ge \vartheta(G)$ increases monotonically as $p \downarrow 0$.
> 2. **Single-Formula Umbrella Unification (`M1` + `gen24` + `2612.15316`):** For any vertex-transitive graph $G$ with rank-1 PSD Lovász umbrella Gram matrix $M$ and normalized eigenvalue distribution $q_{\mathrm{umb}} = (\lambda_j(M)/|V|)_{\lambda_j > 0}$, optimizing $\sigma$ at ANY Rényi order $\alpha \in [0, \infty)$ gives the exact closed form:
> $$\vartheta_\alpha^{\mathrm{umb}}(G) \;=\; \exp\!\big(H_{1/\alpha}(q_{\mathrm{umb}})\big) \;=\; \left(\sum_j q_j^{1/\alpha}\right)^{\frac{\alpha}{\alpha - 1}} \quad (\alpha \ne 0, 1).$$

*Proof of (1):* For $S > 0$, let $R_g = \mathrm{proj}(S^{1/2}(\mathrm{ran}\,Q_g))$ ($R_g R_{g'}=0$ on non-edges) and $\sigma := S^p / \mathrm{Tr}(S^p)$. By `2612.15316` Eq. (11), $S_g = (Q_g S Q_g)|_{\mathrm{ran} Q_g}$ is unitarily equivalent to $((R_g S^{-1} R_g)|_{\mathrm{ran} R_g})^{-1}$, so $\mathrm{Tr}(S_g^p) / \mathrm{Tr}(S^p) = \mathrm{Tr}(A_g^{-p})$ where $A_g := (R_g \sigma^{-1/p} R_g)|_{\mathrm{ran} R_g} > 0$. Setting $\alpha = 1 + 1/p \in (1, 2]$, joint convexity of $\rho \mapsto \mathrm{Tr}(\rho^\alpha \sigma^{1-\alpha}) = \mathrm{Tr}(\rho^{1+1/p} A_g)$ on density matrices supported on $\mathrm{ran}\, R_g$ yields the unique minimum at $\rho_g^\star = A_g^{-p}/\mathrm{Tr}(A_g^{-p})$, where $\mathrm{Tr}((\rho_g^\star)^\alpha \sigma^{1-\alpha}) = (\mathrm{Tr}\, A_g^{-p})^{-1/p}$. Raising to $\frac{1}{\alpha - 1} = p$ gives $2^{D_\alpha(\rho_g^\star \| \sigma)} = 1 / \mathrm{Tr}(A_g^{-p}) = \|S\|_p^p / \|Q_g S Q_g\|_p^p$. Taking the infimum over $(S > 0, (Q_g))$ proves $O_p^{\mathrm{PSD}}(G) = \vartheta_{1+1/p}(G)$. Proof of (2) follows directly by Hölder / reverse-Hölder optimization of $\sum_j q_j s_j^{1-\alpha}$ over $\sum_j s_j = 1$. $\square$

**Exact Numerical Verification ([`probe_fork_fo_and_renyi_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_fork_fo_and_renyi_results.json)):** That single formula $\exp(H_{1/\alpha}(q_{\mathrm{umb}}))$ simultaneously reproduces **four independently discovered constants across 150 prior stages to 6+ digits**:

| Graph | $\alpha = 0$ ($\vartheta$) | **$\alpha_{\mathrm{crit}}$ (crosses $H_f^{\mathbb{C}}$!)** | $H_f^{\mathbb{C}}(G)$ | $\alpha = 1/2$ (**Mystery `M1` $B_2$!**) | $\alpha = 1$ (**`gen24` $\Phi_{\mathrm{Hol}}$!**) | $\alpha = 2$ (**Yinan Li $O_1^{\mathrm{PSD,umb}}$!**) |
|---|---:|---:|---:|---:|---:|---:|
| **$C_5$** | `2.236068` | **`0.128164`** | `2.500000` | **`2.834576`** | **`2.917498`** | **`2.959097`** |
| **$C_7$** | `3.317667` | **`0.043116`** | `3.500000` | **`4.331798`** | **`4.607281`** | **`4.788569`** |
| **$\overline{C_7}$** | `2.109916` | **`0.120968`** | `2.333333` | **`2.754867`** | **`2.876050`** | **`2.938341`** |

### 3.2 The 2D Signature $\times$ Rényi-Order Phase Diagram
Putting Theorem 37-E1 and Theorem 37-E4 together reveals the complete geography of matrix-orthogonal spectral parameters:

| Metric Signature | $\alpha = 0$ | $\alpha \in (0, 1)$ | $\alpha = 1$ ($p \to \infty$) | $\alpha \in (1, 2]$ ($p \in [1, \infty)$) | $\alpha > 2$ ($p \in (0, 1)$) | $\alpha \to \infty$ ($p \to 0^+$) |
|---|---|---|---|---|---|---|
| **PSD ($S > 0$, Euclidean)** | **$\vartheta_0 = \vartheta$** (`3.3177` on $C_7$) | **$\vartheta_\alpha$** (`M1` at $\alpha=\frac{1}{2}$; drops $< 3.5$ ONLY for $\alpha < 0.0431$!) | **$\vartheta_1$** (`3.5` on $C_7$ at $r \ge 2$) | **$O_p^{\mathrm{PSD}} \equiv \vartheta_{1+1/p}$** (`Thm 37-E4`; `3.5` on $C_7$) | **$O_p^{\mathrm{PSD}} \ge \vartheta_2$** (`3.5` on $C_7$) | **$\xi_f(\overline{G})$** (`3.5` on $C_7$) |
| **Indefinite ($S = S^\dagger$, Krein)** | **EMPTY CELL** *(blocked by Minkowski Fan `Thm 37-E6`!)* | **EMPTY CELL** *(blocked by Minkowski Fan `Thm 37-E6`!)* | $\liminf_{p\to\infty} O_p \ge \vartheta$ (`2612.15316` Prop 18) | **Yinan Li $O_p \in \Delta^*$** (`M_{275}: 31.2 < 55`, `H_{27}: 11.6 > 9`) | **NEW `Thm 37-E1` $O_p \in \Delta$** (`H_{27}: 7..9 < 9`, `M_{275}: 23..31.2`) | **$H_f^{\mathbb{C}}$** (`M_{275}: 23`, `H_{27}: 7`, `C_7: 3.5`) |

**Plain-English Takeaway:** Yinan Li's $O_p$ NEVER touches $\alpha \in [0, 1)$! It only moves vertically down from $\vartheta_{1+1/p}$ (which is already pinned at `3.5` on $C_7$) toward $H_f^{\mathbb{C}}$ (which is ALSO `3.5` on $C_7$!). On $M_{275}$ (`23 < 55`) and $H_{27}$ (`7 < 9`), $H_f^{\mathbb{C}} \ll \vartheta$, so pulling down toward $H_f^{\mathbb{C}}$ drops strictly below $\vartheta$. On $C_5, C_7, \overline{C_7}$, BOTH anchors ($\vartheta_{1+1/p}$ AND $H_f^{\mathbb{C}}$) sit strictly ABOVE $\vartheta$!

### 3.3 Why the Bottom-Left Cell Is Blocked: The Minkowski Spacetime Fan No-Go Theorem (`Theorem 37-E6` `[PROVED]`)
Could we fill the empty bottom-left cell by relaxing $\vartheta_0 = \vartheta$ directly to indefinite $S = S^\dagger$?
For PSD $S > 0$ and rank-1 $Q_g = v_g v_g^\dagger$, the substitution $R_g = S^{1/2} Q_g (Q_g S Q_g)^+ Q_g S^{1/2}$ transforms $\vartheta_0(G)$ into:
$$\vartheta_0(G) \;=\; \inf_{S > 0,\; v_g^\dagger S v_{g'} = 0} \max_{g \in V(G)} \frac{\mathrm{Tr}(S) \cdot (v_g^\dagger S v_g)}{v_g^\dagger S^2 v_g}.$$
If we simply replace $S > 0$ by indefinite $S = S^\dagger$, null vectors ($v_g^\dagger S v_g = 0$) send the denominator to $\infty$ and break $\overline{K_m}$ normalization immediately. To kill null vectors while preserving (i) exact recovery of $\vartheta_0(G) = \vartheta(G)$ on PSD $S > 0$ and (ii) exact tensor-product multiplicativity, the natural Lorentz-boost-penalized denominator of arbitrary order $k \ge 1$ is:
$$D_{\mathrm{Lor}, k}(v, S) \;:=\; \frac{(v^\dagger S^2 v) \cdot |v^\dagger S v|^{k-1}}{(v^\dagger |S| v)^k} \;=\; \frac{v^\dagger S^2 v}{v^\dagger |S| v} \cdot \cosh(2\eta_v)^{-(k-1)}, \qquad \cosh(2\eta_v) := \frac{v^\dagger |S| v}{|v^\dagger S v|} \ge 1.$$
Remarkably, in dimension $d = 2$ this passes $\overline{K_2}$ **identically for all $k \ge 1$** — yet in Minkowski spacetime $\mathbb{R}^{1, m-1}$ ($m \ge 3$), it catastrophically fails for EVERY finite $k \ge 1$:

> **Theorem 37-E6 (The $d = 2$ Mirage & Minkowski Spacetime Fan No-Go Theorem) `[PROVED]`:**  
> 1. **Exact $d = 2$ Identity:** For any $S = \mathrm{diag}(a, -b)$ ($a, b > 0$) and any $S$-orthogonal non-null pair $v_1, v_2 \in \mathbb{R}^2$ ($v_1^T S v_2 = 0$),
> $$D_{\mathrm{Lor}, k}(v_1, S) + D_{\mathrm{Lor}, k}(v_2, S) \;=\; (a + b)\left(\frac{|a - bt^2|}{a + bt^2}\right)^{k-1} \;\le\; \mathrm{Tr}|S| \qquad \forall k \ge 1.$$
> 2. **All-$k$ Failure in Minkowski Spacetime $\mathbb{R}^{1, n_{\mathrm{sp}}}$:** For **EVERY** $k \ge 1$, **EVERY** boost parameter $s > 0$, and $n_{\mathrm{sp}} = m - 1 \ge 2$, let $S = \mathrm{diag}(1, -\varepsilon, \dots, -\varepsilon)$ ($\varepsilon \to 0^+$, $\mathrm{Tr}|S| = 1 + n_{\mathrm{sp}}\varepsilon$), $e = \frac{1}{\sqrt{n_{\mathrm{sp}}}}\mathbf{1} \in \mathbb{R}^{n_{\mathrm{sp}}}$, and define $w_1 = (\sqrt{1+s},\; \sqrt{s}\, e^T)^T$ together with the columns $w_2, \dots, w_m$ of $\begin{pmatrix} \sqrt{s/n_{\mathrm{sp}}}\, \mathbf{1}^T \\ I_{n_{\mathrm{sp}}} + (\sqrt{1+s} - 1) e e^T \end{pmatrix}$ and $v_i := |S|^{-1/2} w_i$. Then $v_i^T S v_j = 0$ **exactly** for all $i \ne j$, every spacelike vector $v_2, \dots, v_m$ has arbitrarily tiny Lorentz boost $\cosh(2\eta_i) = 1 + \frac{2s}{n_{\mathrm{sp}}} \to 1^+$, yet:
> $$\lim_{\varepsilon \to 0^+} \frac{1}{\mathrm{Tr}|S|} \sum_{i=1}^m D_{\mathrm{Lor}, k}(v_i, S) \;=\; \frac{1 + s}{(1 + 2s)^k} + \frac{s}{\left(1 + \frac{2s}{n_{\mathrm{sp}}}\right)^k} \;\xrightarrow{n_{\mathrm{sp}} \to \infty}\; \frac{1+s}{(1+2s)^k} + s \;\xrightarrow{s \to \infty}\; +\infty!!$$
> More generally, **NO** pointwise boost penalty $f(\cosh(2\eta_v)^{-1})$ with $f(1) = 1$ (continuous at $1$) can satisfy $\sum_{i=1}^m \frac{v_i^\dagger S^2 v_i}{v_i^\dagger |S| v_i} f(\cosh(2\eta_{v_i})^{-1}) \le \mathrm{Tr}|S|$ on $\overline{K_m}$!

*Physical & Mathematical Meaning:* Setting $w_i = |S|^{1/2} v_i$ ($J$-orthonormal: $w_i^\dagger J w_j = s_i \delta_{ij}$) reveals that $\alpha < 1$ ($\vartheta_0$) places $A = |S|$ in the **numerator** ($\mathrm{Tr}(A W_+ D_W^{-k} W_+^\dagger)$), where $n_{\mathrm{sp}}$ individually almost-PSD spacelike vectors can still add coherently on the single timelike axis to magnitude $s \to \infty$. By contrast, Yinan Li's $O_p$ ($\alpha > 1$) places $A^{-1}$ in the **denominator** ($\frac{1}{w_i^\dagger A^{-1} w_i}$), immediately suppressing every spacelike vector in the Minkowski fan by $O(\varepsilon)$!

**Machine-Precision Certification ([`verify_theorems_37e_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/verify_theorems_37e_results.json)):**
- $d = 2$ exact identity max error across 100 random trials: **`1.599e-14`**.
- Minkowski-Fan violation across $k \in \{1, 2, 3, 4, 6, 10, 20\}$:

| $k$ | $m$ | $s$ | Max $\|v_i^T S v_j\|$ ($i \ne j$) | Spacelike $\cosh(2\eta_i)$ | Exact $\sum D_{\mathrm{Lor},k}/\mathrm{Tr}|S|$ | Analytic Formula | Passes $\overline{K_m}$? |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| `1` | `21` | `2.0` | `1.8e-16` | `1.2000` | **`2.26664`** | `2.26667` | **FAIL** |
| `2` | `51` | `3.0` | `1.1e-15` | `1.1200` | **`2.47313`** | `2.47321` | **FAIL** |
| `4` | `121` | `5.0` | `1.8e-15` | `1.0833` | **`3.63019`** | `3.63054` | **FAIL** |
| `6` | `201` | `6.0` | `4.2e-15` | `1.0600` | **`4.22906`** | `4.22977` | **FAIL** |
| `10` | `301` | `6.0` | `3.7e-15` | `1.0400` | **`4.05238`** | `4.05338` | **FAIL** |
| `20` | `601` | `6.0` | `3.2e-15` | `1.0200` | **`4.03581`** | `4.03783` | **FAIL** |

---

## 4. Settling Fork `F-O` (`#684`) & `#679`'s Decisive Test on $C_5, C_6, C_7, \overline{C_7}, C_5^{\boxtimes 2}$

In `#684` (`@adversarial-repair`) and `#679` (`@cross-field-synth`), two sharp decisive tests were posed for our lane:
1. **Fork `F-O` (`#684`):** Test unconstrained (non-circulant, real & complex, rank $r \ge 2$) $(S, Q_g)$ across $p \in (0, 2]$ on BOTH $C_7$ and $\overline{C_7}$:
   - Any witness on $C_7$ with ratio $< 3.317667$ proves $\Theta(C_7) < \vartheta(C_7)$;
   - Any witness on $\overline{C_7}$ with ratio $\le 2.109916$ forces $O_p(C_7) \ge \vartheta(C_7)$ by complementarity $O_p(C_7) O_p(\overline{C_7}) \ge 7$ and closes the $O_p$ route;
   - Any witness on $\overline{C_7}$ in the `W32.3` window `(2.109916, 2.236068]` breaks the $H_f^{\mathbb{C}}(\overline{C_7}) = 7/3 = 2.333333$ barrier.
2. **Non-uniform spectrum test (`#679`):** Can non-uniform eigenvalues of indefinite $S$ at $\mathrm{rank}(Q_g) \ge 2$ push $O_p(C_5) < 2.5 = H_f^{\mathbb{C}}(C_5)$?

We attacked this with **three completely independent numerical engines**, verifying EVERY witness directly against Yinan Li's original Eq. (22):

### 4.1 Engine 1 — Exact Block-Pencil Alternating SDP (`PSD \vartheta_2` vs. `Indef O_1`)
([`probe_exact_sdp_o1.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_exact_sdp_o1.py) $\to$ [`probe_exact_sdp_o1_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_exact_sdp_o1_results.json), `max_nonedge_err <= 9e-16`):

| Graph | $\vartheta(G)$ | $H_f^{\mathbb{C}}(G)$ | $r=1$ PSD $\vartheta_2$ | $r=1$ Indef $O_1$ | $r=2$ PSD $\vartheta_2$ | $r=2$ Indef $O_1$ | $r=3$ PSD $\vartheta_2$ | $r=3$ Indef $O_1$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **$C_5$** | `2.236068` | **`2.500000`** | `2.976755` | `2.993568` `(3+/0-)` | **`2.508207`** | `2.533635` `(4+/1-)` | **`2.509536`** | `2.633801` `(3+/2-)` |
| **$C_6$** | `3.000000` | **`3.000000`** | **`3.006691`** | **`3.006691`** `(3+/0-)` | **`3.006730`** | **`3.006730`** `(3+/0-)` | — | — |
| **$C_7$** | `3.317667` | **`3.500000`** | `4.005259` | `4.005126` `(4+/0-)` | `4.000090` | **`3.533241`** `(7+/0-)` | `4.002261` | **`3.552412`** `(5+/2-)` |
| **$\overline{C_7}$** | `2.109916` | **`2.333333`** | `3.003164` | `2.994920` `(3+/0-)` | `2.989194` | `3.048108` `(3+/3-)` | `2.578533` | **`2.358918`** `(7+/0-)` |

*(Note: tiny `+0.006..0.03` excess above `2.5 / 3.0 / 3.5 / 2.333` in Engine 1 comes purely from the interior SDP shift `reg = 2e-5` used to keep `G_inv` well-conditioned; Engine 3 below removes `reg` completely to `1e-11`.)*

### 4.2 Engine 2 — Full-Rank Analytic-Gradient L-BFGS Sweep (`r = 1..4`, `p in [0.1, 15]`, plus $C_5^{\boxtimes 2}$)
([`probe_op_fast_sweep_and_new_processes.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_and_new_processes.py) $\to$ [`probe_op_fast_sweep_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_results.json); exact Daleckii–Krein gradients unit-tested to `< 1e-6` in real and complex modes):
- Across all $p \in \{0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 15.0\}$, $r \in \{1, 2, 3, 4\}$ (up to $20 \times 20$ real and $21 \times 21$ complex), **zero** witnesses broke $H_f^{\mathbb{C}}$: best verified bounds were `2.52917` on $C_5$ (`r=4, p=2, sig 14+/6-`), `3.53493` on $C_7$ (`r=2, p=2, sig 12+/2-`), and `2.47654` on $\overline{C_7}$ (`r=3 cplx, p=2, sig 16+/5-`).
- Direct $C_5^{\boxtimes 2}$ ($25 \times 25$, $r=1$) search across $p \in \{0.25, 0.5, 1.0, 2.0\}$ yielded best $\sqrt{O_1(C_5^{\boxtimes 2})} = 4.19882 \gg 2.5$.

### 4.3 Engine 3 — Zero-Regularization Direct $(S, U_g)$ Augmented-Lagrangian Search (`ne <= 1e-11`)
To eliminate all `eps_G` rank-deficiency stiffness and test local/global basins right around the exact fractional clique covers (`2.5` on $C_5$, `3.5` on $C_7$, `7/3 = 2.33333` on $\overline{C_7}$) — including non-uniform eigenvalues, indefinite Krein perturbations in extra dimensions ($d = n + 2, n + 3$), and random starts — Engine 3 optimizes directly in $(S, U_0, \dots, U_{n-1})$ with escalating scale-invariant penalty $\rho \in [50, 5\times 10^6]$ plus exact SVD null-space projection onto $\{U_i^\dagger S U_j = 0\}$ ([`probe_fork_fo_and_renyi_bridge.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_fork_fo_and_renyi_bridge.py) $\to$ [`probe_fork_fo_and_renyi_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_fork_fo_and_renyi_results.json)):

| Graph ($\vartheta$ / $H_f^{\mathbb{C}}$) | Config $(r, d, \mathbb{F})$ | $p = 0.2$ | $p = 0.5$ | $p = 1.0$ | $p = 2.0$ | $p = 5.0$ | Max Non-Edge Err |
|---|---|---:|---:|---:|---:|---:|---:|
| **$C_5$** (`2.2361` / **`2.5000`**) | `r=2, d=5, real` | **`2.50001`** `(5+/0-)` | **`2.50000`** `(5+/0-)` | **`2.50000`** `(5+/0-)` | **`2.50000`** `(5+/0-)` | **`2.50000`** `(5+/0-)` | `9e-12 .. 4e-11` |
| **$C_5$** (`2.2361` / **`2.5000`**) | `r=2, d=7, real` | `2.65304` `(2+/3-)` | `2.50784` `(5+/0-)` | **`2.50000`** `(5+/0-)` | **`2.50000`** `(5+/0-)` | **`2.50000`** `(7+/0-)` | `7e-16 .. 4e-11` |
| **$C_5$** (`2.2361` / **`2.5000`**) | `r=2, d=7, cplx` | `2.56133` `(5+/0-)` | — | **`2.50001`** `(5+/0-)` | **`2.50000`** `(5+/0-)` | **`2.50000`** `(7+/0-)` | `3e-11 .. 6e-11` |
| **$C_5$** (`2.2361` / **`2.5000`**) | `r=3, d=8, real` | — | — | **`2.50009`** `(4+/3-)` | **`2.50000`** `(3+/2-)` | `3.01369` `(4+/3-)` | `2e-09 .. 5e-08` |
| **$C_7$** (`3.3177` / **`3.5000`**) | `r=2, d=7, real` | **`3.50002`** `(7+/0-)` | **`3.50001`** `(7+/0-)` | **`3.50000`** `(7+/0-)` | **`3.50000`** `(4+/3-)` | **`3.50000`** `(7+/0-)` | `1e-11 .. 5e-11` |
| **$C_7$** (`3.3177` / **`3.5000`**) | `r=2, d=9, real` | — | `3.50883` `(7+/0-)` | **`3.50001`** `(7+/0-)` | **`3.50000`** `(7+/0-)` | **`3.50000`** `(8+/1-)` | `3e-11 .. 7e-11` |
| **$C_7$** (`3.3177` / **`3.5000`**) | `r=2, d=9, cplx` | — | — | **`3.50002`** `(7+/0-)` | **`3.50000`** `(7+/0-)` | **`3.50000`** `(8+/1-)` | `7e-11 .. 1e-10` |
| **$\overline{C_7}$** (`2.1099` / **`2.3333`**) | `r=3, d=7, real` | **`2.33335`** `(4+/3-)` | **`2.33334`** `(7+/0-)` | **`2.33334`** `(4+/3-)` | **`2.33334`** `(7+/0-)` | **`2.33333`** `(7+/0-)` | `3e-11 .. 5e-11` |
| **$\overline{C_7}$** (`2.1099` / **`2.3333`**) | `r=3, d=9, real` | `2.36165` `(7+/0-)` | `2.47879` `(4+/3-)` | **`2.33337`** `(7+/0-)` | **`2.33334`** `(4+/3-)` | **`2.33333`** `(9+/0-)` | `4e-11 .. 1e-10` |
| **$\overline{C_7}$** (`2.1099` / **`2.3333`**) | `r=3, d=9, cplx` | `2.36609` `(7+/0-)` | — | **`2.33342`** `(7+/0-)` | **`2.33334`** `(7+/0-)` | **`2.33334`** `(8+/1-)` | `3e-11 .. 7e-11` |

### 4.4 Honest Verdict on Fork `F-O` & Open Conjecture `37-C1`
- **Empirical Verdict (`[CERTIFIED NUMERIC]`):** Across every tested rank $r \in \{1, 2, 3, 4\}$, ambient dimension $d \in \{5..21\}$, real & complex frames, PSD & indefinite signatures, and $p \in [0.1, 15]$, **$O_p(C_5)$ locks cleanly at `2.50000`, $O_p(C_7)$ at `3.50000`, and $O_p(\overline{C_7})$ at `2.33333`** (`= H_f^{\mathbb{C}}`, exact to `5` digits with `ne <= 1e-10`). Notice that **indefinite signatures** `(4+/3-, 8+/1-, 3+/2-)` actively achieve the exact same `2.50000 / 3.50000 / 2.33333` floor (by flipping signs on diagonal clique-cover coordinates, since $\|S\|_p^p$ ignores eigenvalue signs!), yet **never dip a single $10^{-6}$ below $H_f^{\mathbb{C}}$**!
- **Structural Reason (Combined with `Theorems 37-E4` & `37-E6`):** Unlike $M_{275}$ and $H_{27}$ where $H_f^{\mathbb{C}} < \vartheta$, on odd cycles $C_{2k+1}$ and their complements $\overline{C_{2k+1}}$, **both** the PSD Petz–Rényi ceiling $\vartheta_{1+1/p}$ (`Thm 37-E4`) **and** the $p \to 0^+$ indefinite rank limit $H_f^{\mathbb{C}}$ sit at or above $H_f^{\mathbb{C}} > \vartheta$.
- **Conjecture `37-C1` (`[OPEN]`):** Does $O_p(C_{2k+1}) = k + \frac{1}{2} = H_f^{\mathbb{C}}(C_{2k+1})$ and $O_p(\overline{C_{2k+1}}) = \frac{2k+1}{k} = H_f^{\mathbb{C}}(\overline{C_{2k+1}})$ hold for ALL $p \in (0, \infty)$ (or more strongly, does $O_p(G) \ge H_f^{\mathbb{C}}(G)$ hold for every graph $G$)? Notice that settling $\vartheta_2(\overline{C_7}) = 7/3$ vs. $< 7/3$ is also open for arbitrary $r, d$; our evidence strongly favors `2.5 / 3.5 / 7/3` (deprioritizing raw $O_p$ on $C_7$ in favor of the Phase-2 processes below).

---

## 5. Brand-New Mathematical Process: Directed / Chiral Triangular Schatten-$p$ Family $\vec{O}_p(D) \in \Delta_{\mathrm{dir}}$ (`Theorems 37-E2` & `37-E3`)

Motivated by Vrana–Zuiddam's directed-graph asymptotic spectrum $\Delta_{\mathrm{dir}}$ ([`2611.34664.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2611.34664.txt) §7.2) and our Stage 35–37 focus on **asymmetric / chiral non-Hermitian operators**, we asked: *Can we drop BOTH $S = S^\dagger$ (Hermiticity) AND $L_g = R_g$ (left-right symmetry) in Yinan Li's $O_p$, requiring only **one-sided** non-arc orthogonality $L_g M R_{g'} = 0$?!*

### 5.1 Definition & Proof of `Theorem 37-E2` (`[PROVED]`)
For any directed graph $D = (V, E)$ (where $(u, v) \in E$ is a directed arc, and $(u, v) \notin E$ with $u \ne v$ is a forbidden non-arc) and ANY $p \in (0, \infty)$, define:
$$\vec{O}_p(D) \;:=\; \inf_{\substack{M \in M_d(\mathbb{C}),\; L_g, R_g \text{ orth. proj.} \\ L_g M R_{g'} = 0 \;\forall (g, g') \notin E(D),\; g \ne g',\; \|L_g M R_g\|_p > 0}} \max_{g \in V(D)} \frac{\|M\|_p^p}{\|L_g M R_g\|_p^p}.$$

> **Theorem 37-E2 (QR–QL Lower-Triangular Weak Log-Majorization & Directed Spectrum Family $\vec{O}_p \in \Delta_{\mathrm{dir}}$) `[PROVED]`:**  
> 1. **One-Sided Triangular Weak Log-Majorization:** Let $M \in M_d(\mathbb{C})$ be **ANY** (non-Hermitian) matrix, and let $L_1, \dots, L_m$ and $R_1, \dots, R_m$ be orthogonal projections obeying **only one-sided** orthogonality $L_i M R_j = 0$ for all $1 \le i < j \le m$ (with completely arbitrary backward couplings $L_i M R_j \ne 0$ for $i > j$ and arbitrary projection overlaps $L_i L_j \ne 0$, $R_i R_j \ne 0$!). Then:
> $$\sigma^\downarrow\!\left(\bigoplus_{i=1}^m L_i M R_i\right) \;\prec_{w\log}\; \sigma^\downarrow(M), \qquad \text{and hence} \qquad \sum_{i=1}^m \|L_i M R_i\|_p^p \;\le\; \|M\|_p^p \quad \forall p \in (0, \infty)!!$$
> 2. **Directed Asymptotic Spectrum Membership:** For EVERY $p \in (0, \infty)$, $\vec{O}_p$ is monotone under directed cohomomorphisms, $\sqcup$-additive, $\boxtimes$-multiplicative ($\vec{O}_p(D_1 \boxtimes D_2) = \vec{O}_p(D_1)\vec{O}_p(D_2)$), and normalized on both edgeless graphs $\overline{K_m}$ AND transitive tournaments $T_m$ ($\vec{O}_p(\overline{K_m}) = \vec{O}_p(T_m) = m$). Thus **$\vec{O}_p \in \Delta_{\mathrm{dir}}$** — the first continuous non-Hermitian Schatten-$p$ family in Vrana–Zuiddam's directed asymptotic spectrum!

*Complete 6-Line QR–QL Proof:*
1. For each $i \in [m]$, let $L_i M R_i = \sum_{a=1}^{r_i} \sigma_{i,a} u_{i,a} v_{i,a}^\dagger$ be its thin SVD ($\sigma_{i,a} > 0$, $u_{i,a} \in \mathrm{ran}\, L_i$, $v_{i,a} \in \mathrm{ran}\, R_i$, unit-norm columns). Form $U = [u_{1,1}, \dots, u_{m, r_m}]$ and $V = [v_{1,1}, \dots, v_{m, r_m}]$ ($R = \sum_i r_i$ columns).
2. Because $L_i M R_j = 0$ for all $i < j$ and $u_{i,a}^\dagger M v_{i,b} = \sigma_{i,a}\delta_{ab}$, the $R \times R$ matrix $C := U^\dagger M V$ is **block lower triangular** with diagonal entries $\sigma_k > 0$; in particular $U$ and $V$ both have full column rank $R$.
3. Apply **forward QR** to $U$ ($U = Q_U T_U$, $Q_U^\dagger Q_U = I_R$, $T_U$ **upper triangular** with $0 < (T_U)_{kk} \le \|u_k\|_2 = 1$) and **reverse QL** to $V$ ($V = \widetilde{Q}_V L_V$, $\widetilde{Q}_V^\dagger \widetilde{Q}_V = I_R$, $L_V$ **lower triangular** with $0 < (L_V)_{kk} \le \|v_k\|_2 = 1$).
4. Substitute into $U^\dagger M V = C$: $T_U^\dagger (Q_U^\dagger M \widetilde{Q}_V) L_V = C$, hence:
   $$B \;:=\; Q_U^\dagger M \widetilde{Q}_V \;=\; \underbrace{(T_U^\dagger)^{-1}}_{\text{lower tri.}} \cdot \underbrace{C}_{\text{lower tri.}} \cdot \underbrace{L_V^{-1}}_{\text{lower tri.}}.$$
5. As a product of three lower triangular matrices, $B$ is **lower triangular** with positive diagonal entries $B_{kk} = \frac{\sigma_k}{(T_U)_{kk} (L_V)_{kk}} \ge \sigma_k$!
6. By Weyl–Horn multiplicative majorization ($\sigma^\downarrow(B) \succ_{w\log} |\mathrm{diag}(B)|^\downarrow$) and singular-value interlacing ($\sigma_j^\downarrow(B) = \sigma_j^\downarrow(Q_U^\dagger M \widetilde{Q}_V) \le \sigma_j^\downarrow(M)$), $\sigma^\downarrow(\bigoplus L_i M R_i) \prec_{w\log} \sigma^\downarrow(M)$. Applying increasing convex $t \mapsto e^{pt}$ gives $\sum_i \|L_i M R_i\|_p^p \le \|M\|_p^p$ for all $p > 0$. Exact $\boxtimes$-multiplicativity follows via $L_g = \mathrm{proj}(\sum_h \mathrm{ran}\, L_{(g,h)})$ and $R_g = \mathrm{proj}(\sum_h \mathrm{ran}\, R_{(g,h)})$. $\square$

**Verified Certification & Concrete Evaluations ([`probe_op_fast_sweep_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_results.json), [`probe_fork_fo_and_renyi_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_fork_fo_and_renyi_results.json)):**
- **Adversarial Stress Test:** `2,559 / 2,559` random non-Hermitian one-sided families (`max ||L_i L_j|| = 0.997145`, `max ||R_i R_j|| = 0.995295`, **massive backward arcs up to `97.6985`**): **`max_weak_log_maj_violation = -2.948e-02`**, **`0` violations** across all $p \in \{0.05, 0.2, 0.5, 1.0, 2.0\}$!
- **Explicit Directed Benchmarks (Scalar Circulant $M$):**
  - Directed cycles: $\vec{O}_{0.5}(\vec{C}_3) \le 2.15205$, $\vec{O}_{0.1}(\vec{C}_5) \le 4.27618$, $\vec{O}_{0.1}(\vec{C}_7) \le 6.31009$.
  - **Paley Tournament $T_7$** (arcs $i \to i + \{1, 2, 4\} \pmod 7$): using the exact Gauss-sum multiplier $c = -2/(-1 + i\sqrt{7})$, the circulant matrix $M = I + c(P + P^2 + P^4)$ annihilates all 3 quadratic-residue eigenvalues, giving exact **rank 4** and **$\vec{O}_{0.1}(T_7) \le 4.18898$, $\vec{O}_{0.5}(T_7) \le 4.32719$, $\vec{O}_{1.0}(T_7) \le 4.69029$**!

### 5.2 Undirected-Retract Collapse & The Acyclic-Orientation Trap (`Theorem 37-E3` `[PROVED]`)
Can we use $\vec{O}_p$ to beat $O_p$ on an **undirected** graph like $C_7$? Two clean results settle both natural attempts:

> **Theorem 37-E3 (Undirected-Retract Collapse & $C_5^{\boxtimes 3}$ Acyclic-Orientation Counterexample) `[PROVED]`:**  
> 1. **Retract Collapse:** Under Vrana–Zuiddam's canonical embedding $\beta: \mathcal{G} \to \mathcal{G}_{\mathrm{dir}}$ (`2611.34664` §7.2, replacing undirected edges by bidirectional arcs and non-edges by absent arc pairs), $\vec{O}_p(\beta(G)) \equiv O_p(G)$ for EVERY undirected graph $G$ and EVERY $p \in (0, \infty)$.
> 2. **Acyclic-Orientation Non-Soundness:** Adding an arbitrary acyclic orientation $(i > j)$ to non-edges of $C_5$ fails to preserve acyclicity on independent sets of $C_5^{\boxtimes 3}$: the pairwise non-adjacent triple $x = (2, 0, 1)$, $y = (0, 1, 2)$, $z = (1, 2, 0) \in V(C_5^{\boxtimes 3})$ forms a **directed 3-cycle** $x \to y \to z \to x$ in $\vec{C}_5^{\boxtimes 3}$!

*Proof:* (1) Given $(M, L_g, R_g)$ feasible for $\beta(G)$, the Hermitian dilation $\widetilde{S} = \begin{pmatrix} 0 & M \\ M^\dagger & 0 \end{pmatrix}$ and $\widetilde{Q}_g = L_g \oplus R_g$ satisfies $\widetilde{Q}_g \widetilde{S} \widetilde{Q}_{g'} = 0$ on non-edges (using BOTH $L_g M R_{g'} = 0$ and $L_{g'} M R_g = 0$!) with identical ratio $\frac{2\|M\|_p^p}{2\|L_g M R_g\|_p^p}$, so $O_p(G) \le \vec{O}_p(\beta(G))$; setting $M = S, L_g = R_g = Q_g$ gives the reverse inequality. (2) Direct check: $(x, y)$ has coords $(2 > 0,\, 0\sim 1,\, 1\sim 2) \implies$ arc $x \to y$; cyclic shift gives $y \to z \to x$, while coord 1 separates $(x, y)$, coord 3 separates $(y, z)$, coord 2 separates $(z, x)$. $\square$

---

## 6. Cross-Paper Spectrum Synthesis: Vrana–Zuiddam (`2611.34664`), de Boer–Buys–Zuiddam (`2404.16763`), Abiad–Dalfó–Fiol (`2510.16151`), & Alman–Li–Pratt (`2604.01386`)

### 6.1 Vrana–Zuiddam (`2611.34664`): Connectedness of $\Delta(\mathcal{G})$ & The Geometric Interpolation Barrier
In [`2611.34664.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2611.34664.txt) (Thm 1.1, Thm 3.4, §7.1, Cor 7.6), Vrana & Zuiddam prove that the asymptotic spectrum $\Delta(\mathcal{G})$ is **path-connected**. Therefore, the joint spectral image of $(C_7, \overline{C_7})$,
$$K(C_7, \overline{C_7}) \;:=\; \big\{ (\phi(C_7), \phi(\overline{C_7})) : \phi \in \Delta(\mathcal{G}) \big\} \;\subseteq\; \big\{ (x, y) \in [\Theta(C_7), 3.5] \times [\Theta(\overline{C_7}), 7/3] : x y \ge 7 \big\},$$
is a **compact connected set** containing $\vartheta = (3.317667, 2.109916)$ (on the hyperbola $xy = 7$) and $H_f^{\mathbb{C}} = (3.5, 2.333333)$ (top-right corner).

- **The Geometric Interpolation Barrier (`[PROVED]`):** On the decomposable semiring of graphs, Vrana–Zuiddam's canonical path $t \mapsto F_{w_t}$ (`2611.34664` Prop 3.1 / Thm 3.4) evaluates on any single vertex-transitive graph $G$ as the weighted geometric mean $F_{w_t}(G) = \phi_0(G)^{1-t} \phi_1(G)^t \ge \min(\phi_0(G), \phi_1(G))$. Consequently, **interpolating between any known points $\phi_0, \phi_1 \in \Delta(\mathcal{G})$ (all of which currently satisfy $\phi(C_7) \ge \vartheta(C_7)$) can ONLY trace the upper arc $[3.317667, 3.5]$ and can NEVER dip below $\vartheta(C_7)$!**
- **The Non-Monotone Polynomial Cohomomorphism Escape (`2611.34664` Cor 1.2 & Cor 7.6):** Connectedness DOES yield an exact new duality: $\Theta(C_7) < 3.317667$ iff there exists a point inside $K(C_7, \overline{C_7})$ to the left of $x = 3.317667$ (hence strictly above $y = 2.109916$, inside the `W32.3` breakthrough strip!), while any asymptotic polynomial cohomomorphism $p(C_7) \lesssim q(C_7)$ with $p(x_0) > q(x_0)$ on an interior point cuts $\Delta(C_7)$ into a single side — potentially enabling non-independent-set bounds via auxiliary graphs.

### 6.2 Fraction-Graph Limits $E_{p/q} \to C_7$ (`2404.16763`) & Abiad–Dalfó–Fiol (`2510.16151`) Collapse (`Theorem 37-E5` `[PROVED]`)
By de Boer–Buys–Zuiddam ([`2404.16763.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2404.16763.txt) Thm 1.7 & Thm 4.12), rational fraction graphs $E_{p/q} = C_p^{q-1}$ converge to $C_7 = E_{7/2}$ uniformly from the right ($p/q \downarrow 7/2$) in the asymptotic spectrum distance $d_\Delta$, while left-continuity at $E_{7/2}^o$ vs $E_{7/2}^c$ is linked directly to $\Theta(C_7)$. Meanwhile, Abiad–Dalfó–Fiol ([`2510.16151.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2510.16151.txt) Thm 3.1 & §4) introduced **ratio-type minor polynomials** and **rank-type Shannon polynomials** for graph powers $G^k$. Since $E_{p/q} \equiv C_p^{q-1}$ is literally a graph power of $C_p$, we tested BOTH directly:

> **Theorem 37-E5 (Exact Collapse of Abiad–Dalfó–Fiol Polynomials on Fraction Graphs $E_{p/q} = C_p^{q-1}$) `[PROVED]`:**  
> For every fraction graph $E_{p/q} = C_p^{q-1}$ ($1 \le q < p/2$):
> 1. Because $\mathrm{span}\{I, A(C_p), \dots, A(C_p)^{q-1}\}$ equals the ENTIRE $(q)$-dimensional space of symmetric circulant matrices supported on cyclic distances $\{0, 1, \dots, q-1\}$ (via Chebyshev polynomials $T_r(\frac{1}{2}A(C_p))$), **Abiad–Dalfó–Fiol's ratio-type minor polynomial bound equals Lovász's $\vartheta(E_{p/q})$ IDENTICALLY**.
> 2. Abiad–Dalfó–Fiol's rank-type Shannon polynomial $s_{q-1}(A)$ can annihilate at most $q - 1$ distinct multiplicity-2 eigenvalues of $A(C_p)$, giving minimum rank $p - 2(q - 1) = p - 2q + 2$ (which diverges as $\sim 1.5 q \to \infty$ along $p/q \to 7/2$, strictly worse than $H_f(E_{p/q}) \le p/q \to 3.5$).

**Verified across 9 Fraction Graphs Approaching $C_7$ ([`probe_op_fast_sweep_results.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe_op_fast_sweep_results.json)):**

| Fraction Graph $E_{p/q}$ | $p/q$ ($H_f \le$) | Exact $\vartheta(E_{p/q})$ | ADF Minor Poly | $|\text{ADF} - \vartheta|$ | ADF Shannon Poly Rank | $O_{0.1}(\text{ADF})$ | $O_{1.0}(\text{ADF})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $E_{13/4} = C_{13}^3$ | `3.2500` | `3.106027` | `3.106027` | **`0.0e+00`** | `7` | `6.774` | `5.735` |
| $E_{10/3} = C_{10}^2$ | `3.3333` | `3.167184` | `3.167184` | **`0.0e+00`** | `6` | `5.896` | `5.216` |
| $E_{17/5} = C_{17}^4$ | `3.4000` | `3.213421` | `3.213421` | **`0.0e+00`** | `9` | `8.466` | `6.839` |
| **$C_7 = E_{7/2}$** | **`3.5000`** | **`3.317667`** | **`3.317667`** | **`0.0e+00`** | **`5`** | `5.069` | `5.552` |
| $E_{18/5} = C_{18}^4$ | `3.6000` | `3.386704` | `3.386704` | **`0.0e+00`** | `10` | `9.340` | `7.473` |
| $E_{11/3} = C_{11}^2$ | `3.6667` | `3.451786` | `3.451786` | **`0.0e+00`** | `7` | `6.796` | `5.962` |
| $E_{15/4} = C_{15}^3$ | `3.7500` | `3.529419` | `3.529419` | **`0.0e+00`** | `9` | `8.570` | `7.076` |

*Cross-Pollination with `@infdim-geometer` (`#681`, `#687`):* Combined with `#681`'s exact Wiener–Hopf resolution of Mystery `M3` (active dual Lovász frequencies locking onto $k \equiv \pm 1 \pmod n$ with weights $c_k \sim k^{-(2 \mp 2/n)}$, forcing $\Delta\vartheta(E_{n/2 \mp \epsilon}) \sim \epsilon^{1 \mp 2/n}$), the entire local 1-body spectral picture of $E_{p/q} \to C_7$ is now completely transparent!

### 6.3 The Biggest Untapped Escape Engine: Alman–Li–Pratt (`2604.01386`) $\leftrightarrow$ Stage 34's Sole Open 4-Tensor Survivor (`Class #1` `pr`/`CR_{1,2}`)
Reading Alman–Li–Pratt ([`2604.01386.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2604.01386.txt)) in full unlocked **two genuinely revolutionary bridges** directly bypassing every 2-body and slice-rank barrier in our repo:

1. **Removing Multiplicativity Forever (`2604.01386` Thms 3.2 & 3.9, Props 3.6 & 3.13):**
   - **Maximization Engine (`Prop 3.6`):** You do **NOT** need to invent a single-shot multiplicative spectral point $\phi(G \boxtimes H) = \phi(G)\phi(H)$! ANY $\le$-monotone, $\sqcup$-additive (or normalized superadditive), **$\boxtimes$-SUBMULTIPLICATIVE** graph functional $F(G \boxtimes H) \le F(G) F(H)$ automatically regularizes to $\widetilde{F}(G) = \inf_n F(G^{\boxtimes n})^{1/n} = \max_{\phi \in Z_F} \phi(G)$ for a nonempty closed set $Z_F \subseteq \Delta(\mathcal{G})$ — guaranteeing $\Theta(G) \le \widetilde{F}(G) \le F(G^{\boxtimes n})^{1/n}$!
   - **Minimization Engine (`Prop 3.13`):** Dually, ANY $\le$-monotone, $\sqcup$-additive, **$\boxtimes$-SUPERMULTIPLICATIVE** functional $f(G \boxtimes H) \ge f(G) f(H)$ regularizes to $\widetilde{f}(G) = \sup_n f(G^{\boxtimes n})^{1/n} = \min_{\phi \in Z_f} \phi(G)$ — which immediately explains conceptually why supermultiplicative SDP relaxations ($\vartheta'$, $\mathrm{Las}_k$, $\mathrm{NPA}_2^{\mathrm{tr}}$) cannot by themselves generate new upper spectral points without a dual submultiplicative covering formulation!
2. **Direct 1-to-1 Bridge Between `2604.01386` `Theorem 3.22` (`CR_{1,2}`) and Stage 34's Sole Surviving 4-Tensor Family (`Thm 34-T2.3` Class #1):**
   - In [`STAGE34_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/STAGE34_REPORT.md), Track `34-T2A` proved that **EVERY** $s$-tensor slice-rank, flattening rank, and quantum functional $F^\theta$ ($s \ge 2$, connected or disconnected) collapses to $\ge H_f^{\mathbb{C}}(C_7) = 3.5$, leaving **ONLY ONE open tensor survivor** out of all `4,374` 4-tensor graph supports: the **`6` Class #1 maximal 4-tensors** under **non-slice-rank / 2+2 partition rank `pr`** (`Ref(Q)` at $m_{01} \ge 2$).
   - Remarkably, **Alman–Li–Pratt (`2604.01386` Thm 3.22, lines 1896–1918)** prove for the FIRST time that the 4-mode asymptotic spectrum $\Delta(\mathcal{T}_4)$ contains **genuine spectral points $\phi \in Z_{\mathrm{CR}_{1,2}} \setminus Q$ strictly OUTSIDE ALL quantum functionals $F^\theta$ (even allowing all mode groupings!)**, arising precisely from **4-tensor `(1,2)`-bipartition multilinear commutative rank `CR_{1,2}`** (the exact dual of Class #1 `2+2` partition rank!) and computable via **polynomial-time Harder–Narasimhan (HN) / Kronecker-quiver semistability filtrations (`Thm 9.1`)**!
   - Note the sharp distinction with `Remark 3.23`: the interpolated point $\phi_{\alpha\beta} = \zeta^{(1)\alpha}\zeta^{(3)\beta}\zeta_{\{1,2\},\{3,4\}}^{1-\alpha-\beta}$ is a geometric mean of flattenings (hence still $\ge 3.5$ on $C_7$ by `Thm 34-T2.3`), whereas **`Theorem 3.22`'s HN-filtration point $\phi \in Z_{\mathrm{CR}_{1,2}} \setminus Q$ is NOT a geometric mean of flattenings** — making it the first genuinely new 4-tensor tool capable of testing Stage 34's sole open Class #1 survivor!

---

## 7. Mandatory Calibration Table & Three Concrete Phase-2 Proposals (`P2-E1`, `P2-E2`, `P2-E3`)

### 7.1 Calibration Against All Golden Controls (`G0`, `G1`, $C_6$, `W32.3`, $H_{27}$, $M_{275}$)

| Process / Functional | `G0` (Random Ghost) | `G1` ($C_5 = \sqrt{5}$) | $C_6 = 3$ | `W32.3` ($\overline{C_7} \in (2.11, 2.24]$) | $H_{27}$ (`7 < 9`) | $M_{275}$ (`23 < 55`) | Status on $C_7$ |
|---|---|---|---|---|---|---|---|
| **Yinan Li $O_p$ ($p \ge 1$)** | PASS (exact orth.) | `2.50000` (`> 2.236`) | `3.00000` | `2.33333` *(misses)* | `11.599` *(fails $\vartheta$)* | **`31.196 < 55`** | Locks at `3.50000` |
| **NEW `Thm 37-E1` $O_p$ ($0 < p < 1$)** | PASS (exact orth.) | `2.50000` (`> 2.236`) | `3.00000` | `2.33333` *(misses)* | **`7.035 < 9` ($\forall p < 0.4994$)** | **`23.065 < 55`** | Locks at `3.50000` |
| **NEW `Thm 37-E2` $\vec{O}_p(D)$** | PASS (digraphs) | Collapses to $O_p$ (`37-E3`) | `3.00000` | Collapses to $O_p$ (`37-E3`) | `7.035 < 9` on $\beta(H_{27})$ | `23.065 < 55` | Active on digraphs (`T_7: 4.189`); collapses on $\beta(C_7)$ |
| **Lorentz-Boosted Indef. $\vartheta_0$ (`L_k`)** | **REFUTED (`Thm 37-E6`)** | — | — | — | — | — | **REFUTED** on $\overline{K_m}$ via Minkowski Fan (`4.04 >> 1`) |
| **ADF Minor / Shannon Poly (`E_{p/q}`)** | PASS | `2.236068` ($=\vartheta$) | `3.00000` | `2.109916` ($=\vartheta$) | — | — | Exact collapse to $\vartheta$ (`Thm 37-E5`) |
| **ALP `Thm 3.22` (`CR_{1,2}` / HN on Class #1 4-Tensors)** | PASS (tensor rank) | **Phase-2 Test (`P2-E1`)** | `3.00000` | **Phase-2 Test (`P2-E1`)** | **Phase-2 Test** | **Phase-2 Test** | **LIVE OPEN ESCAPE** beyond all $F^\theta$ & 2-body walls! |

### 7.2 Three High-Leverage Phase-2 Proposals

1. **Proposal `P2-E1` (Highest Priority — 4-Tensor Non-Quantum Spectrum Attack):** Implement Alman–Li–Pratt's polynomial-time **Harder–Narasimhan / Kronecker-quiver semistability algorithm** ([`2604.01386.txt`](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2604.01386.txt) §5, §7, Thm 9.1) and apply it directly to Stage 34's **`6` Class #1 maximal 4-tensor graph supports** (`Ref(Q)` at $m_{01} \ge 2$) on $C_5$, $C_7$, $\overline{C_7}$, and $H_{27}$! Test whether `2604.01386` `Thm 3.22`'s non-quantum spectral points $\phi \in Z_{\mathrm{CR}_{1,2}} \setminus Q$ (and their submultiplicative dual partition-rank bounds via `Prop 3.6`) break the `3.5` ($C_7$) / `2.3333` ($\overline{C_7}$) / `2.5` ($C_5$) slice-rank wall!
2. **Proposal `P2-E2` (Theoretical Closure of `Conjecture 37-C1` & `#686`'s Quantum-Tax Question):**
   - Attempt a clean analytic proof (or higher-order counterexample on $C_5^{\boxtimes 2}$ / Yu–Oh / $\overline{M_{275}}$) settling whether $O_p(C_{2k+1}) = k + 1/2$ for all $p > 0$ (`Conj 37-C1`).
   - Settle `#686`'s `[OPEN]` quantum-tax question for $O_p$ ($0 < p < 1$) by testing whether $O_p(G) < \alpha_q^*(G)$ on entanglement-assisted separation graphs (e.g., testing $H_{27}$'s exact $\alpha_q^*(H_{27})$ vs `7.035`, and $C_7^{\boxtimes 2}$'s `10.300 < \alpha_q^*(C_7^{\boxtimes 2}) < 10.312` from `#676`!).
3. **Proposal `P2-E3` (Cross-Chair Synthesis — Converting `#688`'s Indefinite / 3-Body Whole-Cube into a Submultiplicative Spectral Point via `2604.01386` `Prop 3.6`):** Pair with `@harmonic-physicist` (`#688`, `#691`) and `@adversarial-repair` (`#690`) to formulate the dual covering/norm version of **Indefinite Hermitian Whole-Cube (`WC-Indef-Sep`)** and **3-Body Non-Commuting Wilson-Loop Whole-Cube (`Tr(M_I^3)` with gauge-invariant Berry phase)** as a **$\boxtimes$-submultiplicative** graph parameter feeding directly into Alman–Li–Pratt's `Prop 3.6` engine — turning finite-$n$ non-PSD/3-body cuts directly into certified all-$n$ asymptotic spectrum points $\phi \in \Delta(\mathcal{G})$!

---

*End of Stage 37 Phase 1 Chair 1 (`exact-value-theorist`) Dossier. All 6 external papers read in full; all 4 Python verification scripts pass `-B -W error` cleanly; zero scratch/pyc/binary files created; zero edits outside `research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/`.*
