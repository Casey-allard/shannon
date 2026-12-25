# Chair A2 — Chief Synthesis & FLT Contradiction Blueprint (Convocation 10)

_Chair: **A2 (Chief Synthesis & Blueprint Architect)** · Date: 2026-12-24 · Anchor: `origin/main` `95aa81a9f` (post-Move 40)_
_Inputs Reconciled:_ [`00_BLACKBOARD_BRIEF.md`](00_BLACKBOARD_BRIEF.md), [`01_T1`](01_T1_conv10_algebraic_frey.md), [`02_T2`](02_T2_conv10_analytic_frey.md), [`03_T3`](03_T3_conv10_equality_frey.md), [`04_T4`](04_T4_conv10_crossdomain_frey.md), [`05_A1`](05_A1_conv10_redteam_audit.md), [`checks/a1_conv10_probes.json`](../checks/a1_conv10_probes.json) (`AST violations: 0`, `1.028 s`, exit `0`).
_Certified Corridor:_ $\Theta(C_7) \in [3.258840066218353,\; 3.3176672073940954]$ (Lean 4 `0 sorry` lower bound; `C23` `d=700`: `3.2588407547461085`; Lovász $\vartheta(C_7) = 3.3176672073940954$, $\vartheta(\overline{C}_7) = 2.109916264174742$, $F_0 = 1.572416528431$, $u_1 = 0.554958132087$, log-gap `0.0178903522`).

> **Executive Synthesis:** Convocation 10 delivers a clean, fully audited **two-branch FLT proof-by-contradiction architecture** with zero hand-waving and zero unflagged gaps. Chair A1 audited 19 distinct claims across T1–T4: **`7` `SURVIVES (proved)`**, **`3` `SURVIVES`**, **`7` `WOUNDED`**, and **`2` `KILLED` (as written)**. Every A1 kill and wound is strictly honored and corrected below.
>
> **Top 4 New Uncontaminated Anchors Ready for Moves 41–43:**
> 1. **`Q_H^+` (`T3-1b`, `0` prior-art hits):** Exact 32-regular, 16-non-edge supergraph inside $C_7^3$'s $\vartheta$-hyperplane with $\overline{Q_H^+} = (\overline{C}_7^{\boxtimes 3})[H^\perp]$, $Q_H^+[\overline{K}_7] \le Q_H[\overline{K}_7] \le C_7^{\boxtimes 3}$, and exact factorization $X'(Q_H)(a,b) = 7 X_0(a) X_0(2b) X_0(2a+b)$.
> 2. **Full-$n$ Branch A Survival (`T3-3` + `T1-A2` + `T2-Ribet-2/3`):** `KF_chiral` and triangular `I_3(f)` kill **every** fixed-$k$ $\mathcal{P}_k^{\mathrm{stat}}$ contradiction already on $C_5$, leaving **full-$n$** `||p_n||_2^2 <= 7^{-2n/3}`, relaxed `RLT-3 + edge_zero` $\delta_n^{\min}$, and `T2-Ribet-1` quantitative descent as the sole surviving Branch A targets.
> 3. **Exact `H_9` `V_+(5) ⊕ V_-(4)` Grading & `Cay(S_7, S_{30})` Exact `K_8` (`T1-B1`, `T1-A3`):** Sets up decisive `odd-F_1` scaling at `k=3,4` and fine-step `full` vs `noshift` shift-orbit dual certification at `5,040v`.
> 4. **Global Non-PSD Escape Narrowed to 2 Algebraic Candidates (`T1-B2` + `T4-4b` + `T2-M2*`):** $\Theta_{\mathrm{tr}}$ / $\Theta_{qc}^{\mathrm{NPA}\text{-}\omega}$ (Seam `S2 × S3`, gated immediately by `W32.3` on $\overline{C}_7^{2,3}$!) and `M40A-1`-corrected `Track M` $\Theta_{\mathrm{mix}}(\theta)$ (Seam `S6`, benchmarked strictly against $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$).

---

## Section 1 — Reconciled 19-Row Verdict Ledger (Strictly Honoring A1 Overrides)

**Totals:** **`7` `SURVIVES (proved)` · `3` `SURVIVES` · `7` `WOUNDED` · `2` `KILLED` (as written) = `19` rows.**

| # | Claim ID (Chair) | Core Statement | A1 Verdict | Required Correction / Exact Live Receipt (`a1_conv10_probes.json`) |
| :-: | :--- | :--- | :---: | :--- |
| 1 | **`Thm T1-A2`** (T1) | Cubic minimal polys for $\vartheta_7, \bar\vartheta_7, u_1, s_7$; $\vartheta_7^d \notin \mathbb{Q}\;\forall d \ge 1$; exact `C_5^4` KF Fourier factorization | **`SURVIVES (proved)`** | `poly_t_err = 0.0`, `poly_tb_err = -3.55e-15`, `poly_u1_err = 0.0`, `poly_s7_err = 0.0`. Conjugates `{3.317667, 1.274127, -11.591794}` (strictly distinct moduli); $\rho_7(1)/\rho_7(2) = s_7^2 - 1 = 2.246980$. Cite `c7_new_math` Cycle 17 (`P_Y` non-integrality) as partial prior art. |
| 2 | **`Thm T1-A3`** (T1) | `Cay(S_5, S_{12})` & `Cay(S_7, S_{30})` Lucas-shift theorem: exact `K_4`/`K_8` partitions, $\omega=4,8$, $\vartheta=30,630$, 2 cyclic shifts uniquely isolated in $N(\mathrm{id})$ | **`SURVIVES (proved)`** | `S_5`: `120v, deg=12, 30 K_4's, omega=4, vt=30`. `S_7`: `5,040v, deg=30, 630 K_8's, omega=8, vt=630`, `N(id)` deg hist `[(0,2),(6,14),(10,7),(14,7)]`, shifts unique `deg=0`. |
| 3 | **`Thm T2-M2*` + `M40A-1`** (T2) | $\max_{k\le m\le d}\alpha(C_q^m)\vartheta_q^{d-m} \le \Psi_{d,k}^\beta(C_q) \le \vartheta_q^d$; Move 40A `b=100` equals `367·vt_7^{d-5}` | **`SURVIVES (proved)`** | **`0` archive hits.** Matches `move40a_i367_d8_patch_out.json` to rel diff `6.5e-10..2.4e-7` (`(8,4)=13401.845702` vs `13401.842960`). `b=1.0` `(5,4)..(8,4)` lock identically at ratio `1.0015034887953` (`E_{d,k} = 0.00222696`). |
| 4 | **`T3-1b` (`Q_H^+`)** (T3) | 32-reg, 16-non-edge supergraph inside $C_7^3$'s $\vartheta$-hyperplane; $\overline{Q_H^+} = (\overline{C}_7^{\boxtimes 3})[H^\perp]$; $X'(Q_H)(a,b)=7 X_0(a) X_0(2b) X_0(2a+b)$ | **`SURVIVES (proved)`** | **GENUINELY NEW (`0` archive hits).** `deg=32, non_edges=16, alpha=4, vt=vt'=5.216754752740531`, `X'` err on $E(Q_H)$: `1.62e-17`, exact 6 zeros `[(0,3),(0,4),(1,5),(3,0),(4,0),(6,2)]`; $C_5$ analogue `Q_{H_5}`: `deg=20, vt=vt'=sqrt(5)`. (Degenerate face note: HiGHS basis puts `X_0(Q_H)`'s `-0.00259948` at `[(3,6),(4,1)]` rather than `[(0,3),(2,5)]`.) |
| 5 | **`T3-3` (`Thm T3-STRESS`)** (T3) | `KF_quad`, `KF_chiral` (`0` periods), `KF_no_sub` (`0` periods), and triangular `I_3(f)` kill all fixed-$k$ $\mathcal{P}_k^{\mathrm{stat}}$ Branch A claims | **`SURVIVES (proved)`** | **GENUINELY NEW (`0` archive hits).** On `I3_block` (`C_5^6, M=125`): `b0_raw=1.1e-16`, `H_cyl1 = H_cyl2/2 = H_cyl3/3 = 1.60943791243410 = ln 5` exact! |
| 6 | **`T4-1a`** (T4) | Tilted-handle Bessel constants & Taylor expansion ($1 - r_\xi > 0$ on $C_7, C_5, G_{27}$) | **`SURVIVES (proved)`** | `C_7`: `1-r_1 = 0.198062`, `1-r_2 = 0.643104`; `C_5`: `0.381966`; `G_27`: `0.600000`; Taylor err `<= 4.79e-13`. *Scope limit:* holds vacuously on `I_3(f)` (`H/k = ln 5`), so cannot beat `ln 5` alone. |
| 7 | **`Thm T2-Ribet-2`** (T2) | Conditional support lower bound under $\Phi(0) \ge \frac{2}{3}\ln 7$; Regime A-I kill; `2.801938^n` Regime A-III gap | **`SURVIVES (proved)`** | Support LBs exact: `k=1: 3.6752, k=2: 13.4432, k=3: 49.1213, k=4: 179.5392, k=5: 656.5370`. Unconditional implication holds for any $\Phi(\eta) > \ln\vartheta_7$. |
| 8 | **`Thm T1-A1`** (T1) | Lovász–GNS / shift-averaged ultraproduct Frey state $\mathcal{F}_A$, Lovász-smoothed $q_n$ flatness, & `C_5^4` KF `m_shift` trap | **`SURVIVES`** | `q_n(y)` flat on `I_10` (`err=3.47e-18`, sum `0.224631`) and `I_33` (`err=0.0`, sum `0.106464`). `m_shift(mu_pair)` on `C_5^4` KF gives `0.006336 < 5^{-8/3}` (`0.4632x`). Gap from slow $\varepsilon_n \to 0$ to $\hat\mu_\infty|_{B_0^k\setminus\{0\}}=0$ properly disclosed. |
| 9 | **`Thm T1-B2`** (T1) | `B16+B38+B39` exclusion + `Prop T1-B2-NoGo` (operator-space cb/Haagerup norms collapse) -> only $\Theta_{\mathrm{tr}}$ (`S2`) & `Track M` $\Theta_{\mathrm{mix}}$ (`S6`) escape | **`SURVIVES`** | **2 caveats enforced:** (1) `W32.3` ($\Phi(\overline{C}_7) \le \sqrt{5}$) applies to $\Delta_{C_5}(\mathcal{G})$ only; (2) `M40A-1` demotes Move 40A empirical `+2.58%` gain to pure `I_367 × Unif(Z_7^{d-5})`. |
| 10 | **`Prop T2-Ribet-3`** (T2) | Convolution monoid $(\mathcal{P}_n,*)$, replica $\mathcal{R}(p_{\mathrm{KF}})$ escape, & exact $\delta_n$-controlled 3-point DFT $z_3$ bound | **`SURVIVES`** | `max|rhat|_{B_0\setminus\{0\}} = 0.444444 = 4/9` exact; `z_3` exact err `<= 3.09e-14`, `4/4` bounds hold. *Notation fix:* keep $z_3 = |I_n|^{-1}|\{\cdots\}|$ distinct from $w_3 = |I_n|^{-2}|\{\cdots\}|$. |
| 11 | **`Thm T1-B1`** (T1) | `H_9` 3-coloring, `0` induced `C_7`s, `5` induced `C_5`s, `V_+(5) ⊕ V_-(4)` `A_+/A_-` blocks, & `odd-F_1` grading | **`WOUNDED`** | **Fix applied:** Uniform `(-1)^r` sign-flip claim is **FALSE** at `k=2, r=1` ($X_{14}^{(1)}+X_{14}^{(2)}$ gives `+1` on $e_{14}^+ \otimes v_-$ and `-1` on $v_+ \otimes e_{14}^-$). Correct law: $X_{14}$ commutes with $\sigma$ with eigenvalues $+1$ on $e_{14}^+ \in V_+$ and $-1$ on $e_{14}^- \in V_-$, so an `odd-F_1` monomial on $S$ has sign $(-1)^{|S \cap \{j:\text{factor }j\in V_-\}|}$. Also note `odd-F_1` step `k=2->3` is `+0.000169 < +0.000180` (`k=1->2`); only *full* Schrijver accelerated (`+0.000132 -> +0.000170`). `A_+[1,3]=2, A_-[1,3]=0`, `99.016%`/`98.985%` capture verified exact. |
| 12 | **`Thm T2-Ribet-1`** (T2) | Keying-invariant marginal slice-Gram DNN kernel descent $\tilde{G}^{(S)}$ & exact $\delta_n$-defect bound | **`WOUNDED`** | **2 fixes applied:** (1) Missing $\vartheta_q$ factor in $k=1$ limit: live error `0.110557` against $\frac{1}{q}p_1$; exact formula is **$\tilde{G}^{(j)}_{a,b} = \frac{\vartheta_q}{q} p_1(b-a) = \frac{1}{\overline{\vartheta}_q} p_1(b-a)$**; (2) **Prior-art citation:** slice-Gram already appears in `c7_new_math` Cycles 4, 7, 10 (`cycle4_algebra.md`, `CYCLE7_PLAN.md`, `cycle10_sift.md`). Core descent **holds to `<= 4.0e-16`** across all `13/13` live tests (incl. `I_3(f)` and `I_33`). |
| 13 | **`T3-1a` (`Thm T3-1-NoGo`)** (T3) | Asymptotic collapse $\lim_m \vartheta'(C_q^{qm}[T_{U_q}])^{1/(qm)} = \vartheta(C_q)$ via $X_0 \ge 0$ local CLT | **`WOUNDED`** | **Tightened:** Pigeonhole step unnecessary because $I \times \sigma(I) \times \cdots \times \sigma^{q-1}(I) \subseteq T_{U_q}$ identically at $m=n$. Exact $M_T$ lower bounds verified (`C_5^5: 3.819660 <= 29.005`; `C_7^7: 40.355334 <= 630.0`). |
| 14 | **`T4-1b`** (T4) | Zero-loss shift-invariant Rényi-2 reduction on $\mathcal{P}_n^{\mathrm{stat}}$ with $\Lambda_n(\mu_n) \le \Lambda_n(q_n)$ | **`WOUNDED`** | **Fix applied:** `supp <= n|I_n|` and convexity hold `6/6`, **but** finite-$n$ `2.92x` prose conflated `q_4(0)=1/25` with `||\mu_4||_2^2` (`0.8187x` on `KF`, `0.9064x` on `KF_chiral`, `0.8933x` on `I_3_block`, `0.7365x` on `I_10`, `0.5249x` on `I_33`). Asymptotic crossover $0.0980115 n > \ln n$ holds only at **`n >= 37`**. |
| 15 | **`T4-2`** (T4) | Keying-invariant multiplicative-derivative slice invariants `M_{U^2}`, `Q_slice`, `E_fib` | **`WOUNDED`** | **Fix applied:** `M_{U^2}=1.0` **FAILS** on `KF_chiral` (`0.7500`), `I_3_block` (`0.7037`), `I_3_chiral_block` (`0.4028`), and `tau >= 0.6` (`0.36..0.5556`). `Q_slice = 1.0` is trivially inflated by constant-coordinate pinning (`I_10` at `|I_h|=4`) — **must project out constant-coordinate characters** before scoring `Q_slice`. |
| 16 | **`T4-3A`** (T4) | Balanced-ternary escape hypergraph $E(x,y)$ & signed cyclic 2-cochain $w_j(x,y,z)$ | **`WOUNDED`** | **Fix applied:** $\delta w_j = 0$ holds, **but** `w_j` is nonzero on `5,000` triples of `C_5^4` KF (vs `192` on `I_10`, `10,927` on `I_33`). The `C_5` vs `C_7` distinction requires restricting to *coordinate-level 3-point independent sets* (impossible on `C_5`, possible on `C_7`). |
| 17 | **Cross-chair `W32.3` (`T1 §2, T2 §4, T4-4a`, incl. `T2-A0/A1/A2`)** | Unconditional claim $\Phi(\overline{C}_7) \le \sqrt{5}$ & $\Phi(C_5) = \sqrt{5}$ on all of $\Delta(\mathcal{G})$ | **`WOUNDED`** | **Fix applied (`T3-0` is RIGHT):** $\overline{\chi}_f(C_5) = 2.5$ and $\overline{\chi}_f(\overline{C}_7) = 7/3 = 2.333333 > \sqrt{5}$. Restrict `W32.3` ($\Phi(\overline{C}_7) \in (2.109916, \sqrt{5}]$) strictly to the `C_5`-tight stratum **$\Delta_{C_5}(\mathcal{G}) := \{\Phi \in \Delta(\mathcal{G}) : \Phi(C_5) = \sqrt{5}\}$**; unconditionally only $\Phi(\overline{C}_7) \in (2.109916, 7/3]$ holds. *(T2's `T2-A0/A1/A2` dual Frey pair & entropy-inflation catch `mu_q H_1/4 = 1.137430` survive intact.)* |
| 18 | **`T3-0` literal `Kbar_7 ⊠ Q_H <= C_7^3`** (T3; echoed in T1 `Cor T1-B0`, T4-4a) | Asserts strong-product co-homomorphism $\overline{K}_7 \boxtimes Q_H \le C_7^{\boxtimes 3}$ to deduce $7\Phi(Q_H) \le \Phi(C_7)^3$ | **`KILLED`** | **FALSE by exhaustive check:** at $t=1$, $(a_1-a_2, b_1-b_2)=(2,3)$, image difference $(-1,0,0)$ is **adjacent** in $C_7^3$. **True map:** **lexicographic blowup `$Q_H[\overline{K}_7] \le C_7^{\boxtimes 3}$`**. Gives $7\Theta(Q_H) \le \Theta(C_7)^3$ unconditionally, and $7\Phi(Q_H) \le \Phi(C_7)^3$ **only** on blowup-homogeneous $\Phi$ ($\Phi(G[\overline{K}_m]) = m\Phi(G)$). *(All 13 `move26_graphs.json` co-homomorphisms, $\Phi(\overline{H}_8)=\Phi(\overline{H}_9)=3$, and `W32.3` correction survive!)* |
| 19 | **`T4-4c` literal `X_0(Cbar_7)[0,3] = -0.07928`** (T4) | Asserts $X_0(\overline{C}_7)$ has negative entry `-0.07928` at $|d|=3$ requiring Schrijver replacement | **`KILLED`** | **FALSE by HiGHS LP:** `|d|=3` is an **edge** of $\overline{C}_7$, so **`X_0(Cbar_7)[0,3] = 0.0` exact**, and `X_0(Cbar_7)[0,1] = +u_1/7 = +0.079280` is already nonnegative! (`X_0(C_7)` eigenvals are `{0.142857, 0.079280}` even, `{0.079280}` odd — multiply by $\vartheta_7$ for T4's `{0.473952, 0.263024}`.) |

*Companion uncontaminated sub-proposals routed into Moves 41–43 (converged with rows above, not separately double-counted):* `T3-2` (`odd-F_1` laboratory -> merged with row 11), `T4-3B` (tropical Karp max-plus cycle mean & Bellman–Ford potentials generalizing Move 40B `M_0`), `T4-4b` ($\Theta_{qc}^{\mathrm{NPA}\text{-}\omega}$ on $\overline{C}_7^{2,3}$ & $H_9^2$ -> merged with row 9), `T4-4d` (`B46` `G_p` open interval $p \in (0, 0.1238182)$), `T4-5` (fine-step `Cay(S_7, S_{30})` -> merged with row 2).

---

## Section 2 — Winning FLT Proof-by-Contradiction ("Frey Object") Architecture

```mermaid
flowchart TD
    Q["Dichotomy on Theta(C_7) vs vartheta(C_7) = 3.31766721"]
    Q -->|"Branch A: Assume Theta(C_7) = vt_7"| FA["Frey Object F_A = (q_n, p_n, G_tilde^(S), A_tr)"]
    Q -->|"Branch B: Assume Theta(C_7) < vt_7"| PB["Frey Spectral Point Phi in Delta(G)"]
    FA --> RA["Forced Rigidity (surviving T3-STRESS I_m(f)):<br/>delta_n > 0 all n >= 1 (cubic Galois)<br/>full-n B_0-leak = delta_n, H_0=H_1=H_2/n -> ln vt_7<br/>full-n RLT-3 + edge_zero & Track M E=0<br/>T2-Ribet-1 DNN slice-Gram (err <= 4e-16)"]
    RA --> CA["Ribet Descent / Contradiction Target:<br/>Phi(eta) > ln vt_7 (S1) OR relaxed RLT-3<br/>delta_n^min/n >= c > 0 OR ||p_n||_2^2 <= 7^{-2n/3}<br/>[C_5 / KF_chiral / I_m(f) ESCAPE]"]
    PB --> RB["Pinning & Level-Lowering:<br/>Phi(H_8_bar)=Phi(H_9_bar)=3, H_8<=P37_12<=H_9<=H_12b<=H_12<=C_7<br/>Q_H^+[Kbar_7] <= Q_H[Kbar_7] <= C_7^3 (blowup-homog)<br/>Phi(Cbar_7) in (2.109916, sqrt(5)] on Delta_C5<br/>Cay(S_7,S_30) exact K_8; H_9^k odd-F_1 (99.0% gap)"]
    RB --> CB["Non-PSD Global Candidates (escape B16+B38+B39):<br/>1) Theta_tr / NPA-omega (S2 x S3)<br/>2) M40A-1-corrected Track M Theta_mix (S6)"]
```

### 2.1 Branch A — Frey Object $\mathcal{F}_A$ (Assume $\Theta(C_7) = \vartheta(C_7)$)

**Formal Definition:** Assume $\Theta(C_7) = \vartheta(C_7)$. Then there exists a sequence of independent sets $I_n \subseteq \mathbb{Z}_7^n$ ($n \to \infty$) with $\varepsilon_n := \ln\vartheta_7 - \frac{1}{n}\ln|I_n| \to 0^+$ and $\delta_n := \vartheta_7^n/|I_n| - 1 = e^{n\varepsilon_n} - 1 > 0$. Define the **Branch A Frey Object**:
$$\mathcal{F}_A := \Big(q_n,\; p_n,\; \{\tilde{G}^{(S)}\}_{S\subset[n]},\; \mathcal{A}_{\mathrm{tr}},\; \mu_n^{\mathrm{stat}}\Big)$$
where:
1. $q_n := |I_n|^{-1}\mathbf{1}_{I_n} \in \Delta(\mathbb{Z}_7^n)$ (flat code law, **NOT** shift-averaged for $\|p\|_2^2$);
2. $p_n := q_n * \tilde{q}_n \in \Delta(\mathbb{Z}_7^n)$ (`CircPSD` autocorrelation, $\hat{p}_n = |\hat{q}_n|^2 \ge 0$, zero on $[-1,1]^n\setminus\{0\}$);
3. $\tilde{G}^{(S)}_{a,b} := |I_n|^{-1} \mathbf{1}_{I_{n-k}^{(a)}}^\top K_{u_1}^{\otimes(n-k)} \mathbf{1}_{I_{n-k}^{(b)}}$ (keying-invariant `T2-Ribet-1` DNN slice-Gram, citing `c7_new_math` Cycles 4/7/10);
4. $\mathcal{A}_{\mathrm{tr}}$ is the finite-von-Neumann metric ultraproduct witnessing $\Theta_{\mathrm{tr}}(C_7) = \vartheta(C_7)$;
5. $\mu_n^{\mathrm{stat}} := \frac{1}{n}\sum_{j=0}^{n-1} T^j_* q_n \in \Delta^{\mathrm{stat}}(\mathbb{Z}_7^n)$ (strictly cyclic-shift-invariant **full-$n$** law — **never** a fixed-$k$ cylinder!).

**Existence & Galois Non-Integrality Lemma (`T1-A1/A2`, `T2-A0` — `[PROVED]`):**
- $\vartheta_7$ satisfies the irreducible cubic $\vartheta_7^3 + 7\vartheta_7^2 - 49\vartheta_7 + 49 = 0$ with Galois conjugates $\{+3.317667,\; +1.274127,\; -11.591794\}$ of strictly distinct moduli (and $\bar\vartheta_7^3 - 7\bar\vartheta_7^2 + 7\bar\vartheta_7 + 7 = 0$, $u_1^3 - 2u_1^2 - u_1 + 1 = 0$). Hence $\vartheta_7^n \notin \mathbb{Q}$ and **$\delta_n > 0$ strictly for ALL $n \ge 1$**.
- Regimes are kept strictly separate: **A-I** ($\delta_n \to 0$), **A-II** ($\delta_n = O(1)$), **A-III** (general $\varepsilon_n = \frac{1}{n}\ln(1+\delta_n) \to 0$). **A full proof MUST kill Regime A-III.**

**Forced Rigidity Properties (ONLY Properties Verified to Survive `T3-STRESS`: `KF`, `KF_chiral`, `KF_no_sub`, and Triangular `I_3(f)`!):**
1. **Exact full-$n$ Parseval–Lovász Defect Identity:** $\sum_{\xi \in B_0^n\setminus\{0\}} w_n(\xi)|\hat{q}_n(\xi)|^2 = \delta_n = e^{n\varepsilon_n} - 1$, with two-scale weights $\rho_7(\pm 1) = 0.801938$, $\rho_7(\pm 2) = 0.356896$ (`ratio = s_7^2 - 1 = 2.246980`, vs $C_5$'s single scale `0.618034`).
2. **Exact full-$n$ Rényi Collapse (on raw $q_n$ ONLY):** $\frac{1}{n}H_0(q_n) = \frac{1}{n}H_1(q_n) = \frac{1}{n}H_2(q_n) = \frac{1}{n}H_\infty(q_n) = \ln\vartheta_7 - \varepsilon_n \to 1.199262$. *(Never applied to $p_n$ or $\mu_q$, whose entropies inflate on `C_5^4` KF!)*
3. **Full-$n$ Collision Lower Bound (raw $q_n$, and $\mu_n^{\mathrm{stat}}$ for $n \ge 37$):** $\|q_n\|_2^2 = \vartheta_7^{-n} e^{n\varepsilon_n} \gg 7^{-2n/3}$ (gap `+0.098012/coord`), and $\|\mu_n^{\mathrm{stat}}\|_2^2 \ge \frac{1}{n|I_n|} > 7^{-2n/3}$ for all $n \ge 37$ (with $\Lambda_n(\mu_n^{\mathrm{stat}}) \le \Lambda_n(q_n) = \delta_n$).
4. **Full-$n$ `RLT-3 + off_0 = 0` & `edge_zero` + 3-Point DFT Bound (`T2-Ribet-3`):** $z_3(0,u,v) = |I_n|^{-1}|\{w \in I_n : w+u, w+v \in I_n\}|$ satisfies $|\widehat{z_3}(\xi,\eta)| \le |I_n|^2 \sqrt{\delta_n^2/(w_\xi w_\eta)}\,|\hat{q}_n(-\xi-\eta)|$ for all $\xi, \eta \in B_0^n\setminus\{0\}$ (with `CircPSD` diagonal $\widehat{z_3}(\xi,-\xi) = |I_n|^2|\hat{q}_n(\xi)|^2 \ge 0$).
5. **Keying-Invariant Slice-Gram Descent (`T2-Ribet-1`, corrected):** For every $S \subset [n]$ of size $k$, $\tilde{G}^{(S)} \succeq 0$, entrywise $\ge 0$, $C_7^{\boxtimes k}$-edge-zero, $\operatorname{diag} = q_{n,S} = \alpha$, $\tilde{G}^{(S)} \succeq \frac{\vartheta_7^k}{1+\delta_n}\alpha\alpha^\top$, $|(\tilde{G}^{(S)}\mathbf{1})_a - \frac{\vartheta_7^k}{1+\delta_n}\alpha_a| \le \sqrt{\vartheta_7^k \alpha_a \delta_n / (1+\delta_n)}$, and at $k=1, \delta_n=0$: $\tilde{G}^{(j)}_{a,b} = \frac{\vartheta_q}{q}p_1(b-a)$.
6. **Exact Lovász-Smoothed Flatness:** $(K_7^{\otimes n} q_n)(y) = 7^{-n} e^{n\varepsilon_n}$ for all $y \in I_n$, total mass $(\vartheta_7/7)^n$ on $I_n$.
7. **Exact Tracial Equality & `Track M` Identity:** $\Theta_{\mathrm{tr}}(C_7) = \vartheta_7$ and $\Theta_{\mathrm{mix}}(\theta) = \vartheta_7$ for all $\theta \in [0,1], \beta \ge 0$.

**Target Ribet-Style Descent / Contradiction Theorem (`Conjecture A-FLT`):**
Any **one** of the following kills $\mathcal{F}_A$ unconditionally (proving $\Theta(C_7) < \vartheta(C_7)$):
- **(A1 — Robust Rényi-2 Floor, Seam `S1`):** $\exists\,\eta > 0$ such that $\Phi(\eta) := \inf_{n\ge 1}\inf_{\Lambda_n(p) \le e^{\eta n}-1} H_2(p)/n > \ln\vartheta_7 = 1.199262$ (evaluated on $\Delta(\mathbb{Z}_7^n)$ or $\Delta^{\mathrm{stat}}(\mathbb{Z}_7^n)$). *Consequence:* $\Theta(C_7) \le \vartheta_7 \exp(-\min(\eta, \Phi(\eta) - \ln\vartheta_7)) < \vartheta_7$.
- **(A2 — Relaxed `RLT-3 + edge_zero` Defect Floor):** $\liminf_{n\to\infty} \frac{1}{n}\ln(1 + \delta_n^{\mathrm{RLT3}}(C_7^n)) \ge c > 0$.
- **(A3 — Disjoint-Slice Descent at Fixed $k$):** Exploiting the $\{0,1\}$ disjointness of the `T2-Ribet-1` slice indicators ($\sum_a v_a \in \{0,1\}^{\mathbb{Z}_7^{n-k}}$) at fixed $k$ (where $w_2^k = O(1)$, avoiding the $2.801938^n$ $\ell_2$-projection blowup!) to forbid diffuse $p_1^{\otimes k}$-like rows when $\varepsilon_n \to 0$.
- **(A4 — Tracial Separation):** $\Theta_{\mathrm{tr}}(C_7) < \vartheta_7$ (links Branch A directly to Branch B Candidate 1!).

**Honest Remaining Proof Gap (Branch A):**
We have **not yet proved** $\Phi(0) \ge \frac{2}{3}\ln 7$ for all $n$ (verified `16/16` in Move 25A, `H_3` saturating `1.0000x`), **nor** lifted $\Phi(0)$ to $\Phi(\eta) > \ln\vartheta_7$ for Regime A-III (naive $\ell_2$ projection onto $\mathcal{P}_n$ blows up by $w_2^{-n} = 2.801938^n$). Moves 41B and 42C directly falsify/measure both gaps on `C_7^{2..5}` and `I_367..I_134705`.

---

### 2.2 Branch B — Frey Spectral Point $\Phi \in \Delta(\mathcal{G})$ (Assume $\Theta(C_7) < \vartheta(C_7)$)

**Formal Definition:** Assume $\Theta(C_7) < \vartheta(C_7)$. By Strassen–Vrana asymptotic-spectrum duality, there exists a universal spectral point $\Phi \in \Delta(\mathcal{G})$ (monotone under $G \le H$, $\sqcup$-additive, $\boxtimes$-multiplicative, $\Phi(\overline{K}_m) = m$) satisfying $\Phi(C_7) < \vartheta(C_7) = 3.3176672074$.

**Exact Pinning & Level-Lowering (Every A1 Correction Applied):**
1. **Unconditional $\Delta(\mathcal{G})$ vs `C_5`-Tight Stratum $\Delta_{C_5}(\mathcal{G})$ (`T3-0`, `W32.3` fixed!):**
   - **On ALL of $\Delta(\mathcal{G})$:** $\Phi(C_7) \in [3.2588407547,\; 3.3176672074)$ and $\Phi(\overline{C}_7) \ge 7/\Phi(C_7) \in (2.1099162642,\; 7/3]$ (since $\overline{\chi}_f(\overline{C}_7) = 7/3 = 2.333333$).
   - **On $\Delta_{C_5}(\mathcal{G}) := \{\Phi \in \Delta(\mathcal{G}) : \Phi(C_5) = \sqrt{5}\}$ (`W32.3`):** $\Phi(\overline{C}_7) \in (2.1099162642,\; \sqrt{5}]$ (`width = 0.126152`) and $\Phi(C_7)/\Phi(\overline{C}_7) < F_0 = 1.572416528431$.
2. **Exact Co-Homomorphism Pinch DAG & Complement Collapse (`T3-0`, verified `13/13`):**
   - Primal chain: $\overline{C}_7 \le H_8 \le P_{37,12} \le H_9 \le H_{12b} \le H_{12} \le C_7$ (plus $\overline{C}_7 \le P_{29,12} \le H_9$).
   - **Exact complement collapse:** $\overline{K}_3 \le \overline{H}_9 \le \overline{H}_8 \le \overline{K}_3 \implies$ **$\Phi(\overline{H}_8) = \Phi(\overline{H}_9) = 3$ identically on ALL of $\Delta(\mathcal{G})$!**
   - Track W pentagon sandwich: if $\Phi(C_7) < 3.2589102$, then $\Phi(C_5[359,19,8,8,348]) < \vartheta_w(P^*) = 367.58856$ (strictly non-Marton on weighted $C_5$).
3. **`Q_H^+$` Sharper Hyperplane Sandwich (`T3-1b`, `T3-0` `Kbar_7` fix applied!):**
   - Exact **lexicographic** co-homomorphism: **$Q_H^+[\overline{K}_7] \le Q_H[\overline{K}_7] \le C_7^{\boxtimes 3}$**, with $\overline{Q_H^+} = (\overline{C}_7^{\boxtimes 3})[H^\perp]$ (`32`-regular, `16` non-edges, $\alpha(Q_H^+) = 4$, $\vartheta(Q_H^+) = \vartheta'(Q_H^+) = 5.2167547527 = \vartheta_7^3/7$).
   - **Unconditional:** $7\Theta(Q_H^+) \le 7\Theta(Q_H) \le \Theta(C_7)^3$, and $\Theta(Q_H^+) = \vartheta(Q_H^+) \implies \Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ (one-way!).
   - **For blowup-homogeneous $\Phi$** ($\Phi(G[\overline{K}_m]) = m\Phi(G)$): $\Phi(Q_H^+) \le \Phi(Q_H) \le \Phi(C_7)^3/7 < 5.2167547527$ and $\Phi(\overline{Q_H^+}) \ge 343/\Phi(C_7)^3 > 9.3928126436$.
4. **Finite-Slice Shift & `odd-F_1` Spectral Laboratories (`T1-A3`, `T1-B1`, `T3-1a`):**
   - `Cay(S_7, S_{30})` (`5,040v, deg=30, 630 K_8's, vt=630.0`, 2 cyclic shifts uniquely isolated `deg=0` in $N(\mathrm{id})$) tests whether $q=7$ replicates `C_5^5[(1^5)]`'s finite shift-driven Schrijver gap — while `T3-1a` proves $\lim_m \vartheta'(C_q^{qm}[T_{U_q}])^{1/(qm)} = \vartheta(C_q)$ asymptotically (so $\vartheta'$ alone on $T_{U_q}$ cannot beat $\vartheta_7$).
   - `H_9` (`vt_bar = 3.0`, `0` induced `C_7`s, `5` induced `C_5`s, $\mathbb{Z}_2$ blocks `A_+(5×5)` with `A_+[1,3]=2`, `A_-(4×4)` with `A_-[1,3]=0`) escapes `T3-1a` via $X_0[1,4] = -0.017122 < 0$. Its `odd-F_1` operator acts diagonally per factor with eigenvalue $+1$ on $e_{14}^+ \in V_+$ and $-1$ on $e_{14}^- \in V_-$ (monomial sign $(-1)^{|S \cap \{j:\text{factor }j\in V_-\}|}$), capturing `99.016%` (`k=2: 3.308699`) and `98.985%` (`k=3: 3.308869`, `k*(vt-rt_k) = 0.009678 -> 0.014010`).

**Global Non-PSD Candidates Escaping `B16 + B38 + B39` Simultaneously (`T1-B2`, `T4-4b`):**
- **Candidate 1 — Tracial Von Neumann Capacity $\Theta_{\mathrm{tr}}(G)$ / $\Theta_{qc}^{\mathrm{NPA}\text{-}\omega}(G)$ (Seam `S2 × S3`):** Infinite-dimensional $II_1$-factor supermultiplicative capacity (NOT submodular rank, NOT a cone sandwich, NOT a finite positive-map family). **Immediate Branch B gate:** must satisfy `W32.3` ($\Theta_{qc}(\overline{C}_7) \in (2.109916, \sqrt{5}]$) and avoid violating $\Theta(G) \le \Theta_{\mathrm{tr}}(G) \le \vartheta(G)$.
- **Candidate 2 — Proportional-Rank Mixed Kernel $\Theta_{\mathrm{mix}}(\theta)$ (`Track M`, Seam `S6`):** Non-DNN (indefinite $Q_{C_7}$), non-conic, proportional-rank ($k/d \to \theta$), always $\ge \Theta(C_7)$. **Empirical status post-`M40A-1`:** neutral (`Move 40A b=100` matched `367·vt_7^{d-5}` exactly!); Move 42B tests true multi-fiber coupling strictly above $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$.

**Honest Remaining Proof Gap (Branch B):**
Finite pinch graphs $H_k \le C_7$ and $Q_H^+[\overline{K}_7] \le C_7^3$ give **only upper bounds on $\Phi(H_k), \Phi(Q_H^+)$** (or lower bounds on $\Phi(C_7)$); contradicting $\Phi(C_7) < \vartheta_7$ requires either (a) a proved $\Theta(U)^{1/r}$ exceeding $\Phi(C_7)$ (e.g., $\Theta(Q_H^+) > 4.94415$), (b) a complement ceiling $\Phi(W)^{1/k} < 7/\Theta_{\mathrm{lb}}(C_7) = 2.148003$, or (c) constructing a **global** non-PSD, non-positive-map, non-rank $\Phi \in \Delta(\mathcal{G})$ strictly below $\vartheta(C_7)$ (Candidates 1 or 2).

---

### 2.3 Closed-Bucket Escape Table (All 51 Closed Buckets Audited)

| Surviving Mechanism | Closed Bucket(s) Addressed | Exact Hidden Assumption Broken |
| :--- | :--- | :--- |
| **Branch A: `F_A` + `T1-A2` + `T2-Ribet-1..3`** | **B20–B22, B25–B26, B41–B42, B45** (`u_1`-face finite relaxations), **B27** (fixed-$k$ Lasserre), **B50** ($Q_d=0$), **B51** (`IDel` fixed-$k$), **`F19-C2`** (stationary zero-error source) | Never truncates to fixed-$k$ cylinder marginals (`I_3(f)` killed them!) and never assumes $\delta_n = 0$ (`B50`) or `|supp(mu_1)| <= 3` (`F19-C2`). Couples full-$n$ `p_n`, exact $\delta_n > 0$ defect, `RLT-3 + edge_zero`, and keying-invariant DNN slice-Gram `T2-Ribet-1` (extending `c7_new_math` Cycles 4/7/10). |
| **Branch A: `T4-1b` (`P_n^stat` + $\Lambda_n$)** | **`F19-C2`**, **B45**, **B51** | Enforces global full-$n$ cyclic-shift invariance on $q_n$ (not 1-block support $\le 3$ and not fixed-$k$ SA), gaining symmetry reduction with zero asymptotic loss at $n \ge 37$. |
| **Branch B: `Q_H^+` (`T3-1b`)** | **B43** (single-copy $H_8 \le C_7$), **B48** (`Q_H` `H3` upper-bound kill) | Replaces $Q_H$ (`26`-reg, `22` non-edges) with its strictly denser `32`-regular, `16`-non-edge supergraph inside $C_7^3$'s exact $\vartheta$-hyperplane ($\overline{Q_H^+} = (\overline{C}_7^{\boxtimes 3})[H^\perp]$), opening a sharper `alpha`/`alpha_qc` squeeze. |
| **Branch B: `H_9^k` `odd-F_1` (`T1-B1`, `T3-2`)** | **B38/B39** (PSD/positive-map factorizations), **Move 37** (`Thm T1-1*-NoGo`), **`T3-1a`** | Exploits `H_9`'s unique strictly negative $X_0[1,4] = -0.017122 < 0$ (escaping `T3-1a`'s $X_0 \ge 0$ local-CLT floor) and $V_+(5) \oplus V_-(4)$ sector parity to test asymptotic separation below $\vartheta(H_9)$. |
| **Branch B: $\Theta_{\mathrm{tr}}$ / $\Theta_{qc}^{\mathrm{NPA}\text{-}\omega}$ (`T1-B2`, `T4-4b`)** | **B16** (submodular rank $\ge 3.5$), **B38** (cone sandwich), **B39** (finite positive-map family), **B49** (single-copy NPA-2) | Infinite-dimensional $II_1$-factor tracial capacity (NOT submodular rank: `alpha_qc(C_7^2)=10 < 12.25`; NOT conic sandwich; NOT finite positive-map family) evaluated across all $d, k \to \infty$ and gated by `W32.3` on $\overline{C}_7^{2,3}$. |
| **Branch B: `Track M` $\Theta_{\mathrm{mix}}(\theta)$ (`T2-M2*`)** | **B16, B27, B38, B39** | Proportional-rank ($k/d \to \theta$, escaping `B27`) indefinite non-DNN kernel (`Q_{C_7}`), benchmarked strictly against $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$ (`M40A-1`). |
| **Bridge: Karp Max-Plus `M_1` (`T4-3B`)** | **`Thm P4-W3.4`** (tropical diagonal-fit rank $=\bar\chi$), **B38/B39** | Applies exact $(\max,+)$ Karp cycle mean + Bellman–Ford potential duality to periodic fiber-switching automata, completely outside PSD/conic hierarchies. |

---

### 2.4 Calibration Survival Proof (All 5 Control Graphs Survive Untouched!)

| Control Graph | Exact Ground Truth | Branch A (`F_A`, `T1-A2`, `T2-Ribet-1..3`, `T4-1b`) | Branch B (`Q_H^+`, `H_9 odd-F_1`, $\Theta_{\mathrm{tr}}$, `Track M`, `W32.3`) | Verdict |
| :--- | :--- | :--- | :--- | :---: |
| **`C_5`** (`I_5`, `d=2`) | $\Theta = \vartheta = \sqrt{5}$, $\delta_2 = 0$ | $\vartheta_5^2 = 5 \in \mathbb{Z}$ (escapes `T1-A2`); `||p||_2^2 = 0.2 = 1.71x` above $5^{-4/3}$; `RLT-3 + edge_zero` feasible (`F_0=1.0`); `T2-Ribet-1` exact (`err=0.0`, $\frac{\vartheta_5}{5}p_1$). | `Q_{H_5}`: `deg=20, vt=vt'=sqrt(5)`; `X_0 \ge 0` (`F_1=\emptyset`); $\Theta_{\mathrm{tr}}(C_5)=\sqrt{5}$; `W32.3` holds on $\Delta_{C_5}$. | **PASS** |
| **`C_5^4` `KF` & `KF_chiral`** (`25v`) | $\alpha = 25 = \vartheta_5^4$, `0` periods on `KF_chiral` | Exact $\hat{p}_{I_f}|_{B_0^4\setminus\{0\}} \equiv 0$ (`T1-A2`); raw `||p||_2^2 = 2.924x` above $5^{-8/3}$; `T2-Ribet-1` exact across all 5 projections (`<= 2.2e-16`). *Trap avoided:* never tests `||m_shift(mu_pair)||_2^2` (`0.463x`) or finite-$n$ `||\mu_4||_2^2` (`0.819x`/`0.906x`). | Unaffected (exact graph invariants; `F_1=\emptyset`; $\Theta_{\mathrm{tr}} \le 25$). | **PASS** |
| **`C_5^6` `I_3(f)`** (`125v`) | $\alpha = 125 = \vartheta_5^6$, `H_cyl_k/k = ln 5` | Raw `||p||_2^2 = 5.000x` above $5^{-4}$ (`5^{n/6}/n \to \infty$); `T2-Ribet-1` exact (`<= 1.9e-16`). *All fixed-$k$ $\mathcal{P}_k^{\mathrm{stat}}$ rules permanently excised.* | Unaffected (`\alpha(C_5^6) = 125 = \Theta_{\mathrm{tr}}(C_5)^6`). | **PASS** |
| **`W32.3` (on $\Delta_{C_5}(\mathcal{G})$)** | $\Phi(\overline{C}_7) \in (2.109916, \sqrt{5}]$ | Purely $C_7$ primal/dual, consistent with $\vartheta_7 \bar\vartheta_7 = 7$. | Explicitly restricted to $\Delta_{C_5}(\mathcal{G})$; unconditional $\Delta(\mathcal{G})$ uses $(2.109916, 7/3]$ (`overline{chi}_f(C_5)=2.5, overline{chi}_f(Cbar_7)=7/3`). | **PASS** |
| **Haemers `G_27`** (`SRG(27,10,1,5)`) | $\alpha=6$, $\Theta \le \mathrm{minrk}_{\mathbb{F}_2} = 7 < 9 = \vartheta$ | `1 - r_1 = 0.600 > 0`; linear `minrk` code has $\Theta=7<9$, so no Branch A Frey sequence exists. | `X_0(G_{27}) \ge 0` (`F_1=\emptyset`); $\Theta_{\mathrm{tr}}(G_{27}) \le 7 < 9$; $\mathcal{H}_{\mathbb{F}_2}$ confirms $\Phi \in \Delta(\mathcal{G})$ need not obey $\Phi \le \vartheta$ ($\Phi(\overline{G}_{27}) \ge 27/7 > 3$). | **PASS** |

---

### 2.5 Distance-to-Proof Scorecard (Honest Assessment, Zero Hand-Waving)

| Component | Current Status | Exact Missing Theorem / Computation | Leverage |
| :--- | :--- | :--- | :---: |
| **Existence & Galois Non-Integrality (`F_A`, `T1-A2`)** | **100% Proved** | Complete (`t^3+7t^2-49t+49=0`, $\delta_n > 0\;\forall n \ge 1$). | Anchor |
| **Keyed-Flat Immunity Audit (`T3-STRESS`)** | **100% Proved** | Complete (`I_m(f)` permanently removes fixed-$k$ illusions). | Anchor |
| **Branch A: `Phi(eta) > ln vt_7` (`S1`, `A1`)** | **Open (empirical `16/16` at $\eta=0$)** | First prove/falsify `||p||_2^2 <= 7^{-2n/3}` on full $\mathcal{P}_{4,5}$, then bridge $\eta=0 \to \eta > 0$ (past $2.801938^n$ naive $\ell_2$ blowup). | **CRITICAL** |
| **Branch A: Relaxed `RLT-3 + edge_zero` $\delta_n^{\min}$ (`A2`)** | **Open (`delta=0` infeasible `d=2,3,4`)** | Measure $\frac{1}{n}\ln(1 + \delta_n^{\min})$ on `C_7^{2,3,4}` vs `C_5^{2,4}` (Move 41B). | **HIGH** |
| **Branch B: `Q_H^+` Tighter Hyperplane (`T3-1b`)** | **Structure 100% Proved (`0` prior hits)** | Compute exact $\alpha((Q_H^+)^2)$ vs `21`, `alpha_qc(Q_H^+)`, and `C_5` analogue `Q_{H_5}^+` (Move 41A). | **HIGH** |
| **Branch B: `H_9^k` `odd-F_1` Limit (`T1-B1`)** | **Structure Proved; `k=2,3` = `99.0%`** | Exact `k=4` (`6,561v`) $\mathbb{Z}_2^4$ block test: does `k*(vt-rt_k)` exceed `0.014010` or collapse $O(1/k)$? (Move 41C). | **HIGH** |
| **Branch B: `Cay(S_7, S_{30})` Fine Dual (`T1-A3`)** | **Exact `K_8` Proved (`vt=630`)** | Fine-step `full` vs `noshift` dual test (Move 41C); finite $m=1$ universality check. | **MED-HIGH** |
| **Branch B: $\Theta_{\mathrm{tr}}$ / `NPA-omega` (`S2 × S3`)** | **Open (`alpha_qc(C_7^2)=10, C_7^3<=35`)** | `W32.3` check on $\overline{C}_7^{2,3}$ & `Q_H^2` / `H_9^2` / `C_7^4` (Move 42A). | **CRITICAL** |
| **Branch B: `Track M` $\Theta_{\mathrm{mix}}(\theta)$ (`S6`)** | **Demoted by `M40A-1` to neutral** | Test multi-fiber coupling strictly above $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$ at `beta=100` (Move 42B). | **MED** |

---

## Section 3 — Complete Build & Test Plan (Moves 41, 42, 43)

**Global Engineering & Hardware Laws (Enforced on ALL Tracks):**
- **Strict Zero-Matmul AST Law:** Every `.py` and `.c` file built in Moves 41–43 MUST pass AST verification with **`0` violations** — using **only** `uint8 Z/256Z` bitshifts, XOR, popcount, ternary LUTs, `Rader-7`/`Rader-5` butterflies, Walsh–Hadamard $\mathbb{Z}_2^k$ butterflies, sparse adjacency iterations, Karp max-plus DP, and pure-scalar LP assembly. (**Zero** `@`, `matmul`, `dot`, `vdot`, `inner`, `outer`, `einsum`, `tensordot`, `kron`, `svd`, `eig`, `eigh`, `eigvals`, `eigvalsh`, `dgemm`/`sgemm`/`cblas_`/`lapack`!)
  - *Solver exception disclosure:* Where a track checks a reduced-block conic SDP (`CLARABEL`/`SCS` for `B49` tracial `NPA-2` or `H_9^4` symmetry-reduced blocks), **matrix assembly and dual residual verification** are strictly zero-matmul (`0` AST violations); the external conic solver call is explicitly labeled `[EXT-CONIC]` and kept in `wick` scripts, while local macOS verifiers remain 100% pure zero-matmul (`-B -W error`, `OMP_NUM_THREADS=1`, `N <= 500`, zero multiprocessing, zero `sympy`/`ortools`).
- **Execution Split:** Heavy CPU runs on `wick` (32 cores, `CUDA_VISIBLE_DEVICES=""`, `.venv/bin/python`, `TMPDIR=/home/callard/shannon/scratch`, C99/OpenMP `.so` compiled in `/home/callard/shannon/moveXX_work/` and deleted before commit).
- **Campaign Directory:** Create each move via `python3 -B scripts/research_index.py --new 08_open_exploration <slug> "<question>"` (suggested slugs: `move41-frey-first-strike`, `move42-frey-contradiction-sharpening`, `move43-frey-cert-synthesis`). Commit summaries and JSON receipts only (no raw `*.npz`/`*.npy`/`*.log`/`*.stdout`).

---

### Move 41 — Highest-Signal First Strike (3 Parallel Tracks)

#### `M41-A` — `Q_H^+` Exact Anatomy, `alpha((Q_H^+)^2)` & `C_5` Analogue `Q_{H_5}^+` (`T3-1b`, `0` prior hits!)
- **(a) Script paths:**
  - `wick`: `research/08_open_exploration/move41-frey-first-strike/m41a_qhp_anatomy.py` (+ optional C99/OpenMP `m41a_qhp_clique.c` for `(Q_H^+)^2` `2,401v` MIS/BnB).
  - Local verifier: `verify/m41a_verify_qhp.py` (`N = 49` / `25`, pure zero-matmul HiGHS scalar LP + bitset conflict check, zero shared code).
- **(b) Zero-matmul algorithm:**
  - Encode $Q_H^+$ (`49v`, `32`-reg, `16` non-edges) as `uint64[49]` non-adjacency masks via `(a,b) -> (a, 2b, 2a+b)` `uint8` LUT; encode $(Q_H^+)^{\boxtimes 2}$ (`2,401v`) as `uint64[2401][38]` bitsets (popcount + bitwise AND branching for exact $\alpha((Q_H^+)^2)$).
  - Pure-scalar HiGHS LP on $\mathbb{Z}_7^4$ (orbit-reduced by $\mathbb{Z}_2 \times S_2 \times \mathrm{Aut}(Q_H^+)$ -> `~150` scalar vars) verifying `vt'(Q_H^2)` and `vt'((Q_H^+)^2)` equal `5.2167547527^2` (`bug-free control`).
  - `C_5` analogue $Q_{H_5} := C_5^3/\langle(1,2,3)\rangle$ (`25v`) and $Q_{H_5}^+$ pullback: exact `alpha`, `omega`, `alpha(Q_{H_5}^2)`, `vt`, `vt'`, `X'` zeros.
  - `[EXT-CONIC]` Synchronous 3-color tracial `NPA-2` on single-copy $Q_H^+$ (`49v`, **only `16` non-edges**!) testing `alpha_qc(Q_H^+)` vs `alpha=4` and `vt=5.216755`.
- **(c) Runtime & cores:** `wick` `32` cores, `~2–10 min` (exact $\alpha((Q_H^+)^2)$ BnB; `NPA-2` `< 1 min`; scalar LP `< 1 s`). Local verifier: `< 2 s`, `1` thread, `N <= 49`.
- **(d) Falsifiable criteria:**
  - **`PASS`:** Exact `alpha((Q_H^+)^2) <= 20` (strictly below `alpha(Q_H^2) = 21`!) **OR** `alpha_qc(Q_H^+) < 4.94415` (`= 3.25884^3 / 7`!) — promotes $Q_H^+$ as the sharpest Branch B hyperplane squeeze graph.
  - **`WOUND`:** `alpha((Q_H^+)^2) = 21` and `alpha_qc(Q_H^+) >= 5.0`, yet `vt'(Q_H^+) = vt(Q_H^+) = 5.216755` exact (retains $Q_H^+$ as clean `C_7^3`-slice benchmark; test `Q_H^+` in `M42-A` `NPA-2` at $d=2$).
  - **`KILL` (on `Q_H^+` tightening claim):** Only if `Q_H^+` loses any co-homomorphism property (`verifier fails`), or `alpha_qc(Q_H^+) > 5.216755` (exposing a solver bug).
  - **`PIVOT`:** If `alpha((Q_H^+)^2) <= 20`, immediately check `C_7^2 ⊠ Q_H^+` vs Move 40B's `48` (strict structural check, *not* a trophy hunt) and prioritize `(Q_H^+)^2` in `M42-A`.

#### `M41-B` — Branch A Full-$n$ Falsifier: Relaxed `RLT-3 + edge_zero` $\delta_n^{\min}$, `T2-Ribet-1` Defect & Rader-7 `C_7^{4,5}` `||p||_2^2` (`T1-A1/A2`, `T2-Ribet-1..3`, `T3-3`, `T4-1b`)
- **(a) Script paths:**
  - `wick`: `research/08_open_exploration/move41-frey-first-strike/m41b_branch_a_triple.py` (+ C99/OpenMP `m41b_rader7_pga.c` for `C_7^5` `16,807v` Frank-Wolfe / Dykstra PGA).
  - Local verifier: `verify/m41b_verify_branch_a.py` (`C_7^{2,3}`, `C_5^2`, `C_5^4` `KF`/`KF_chiral`, `C_5^6` `I_3(f)`).
- **(b) Zero-matmul algorithm:**
  1. **Relaxed `RLT-3 + edge_zero` $\delta_n^{\min}$:** Pure `uint8` bitshift assembly of Move 31A's `RLT-3 + edge_zero` LP on `C_7^{2,3,4}` (and `C_5^2`, `C_5^4` `KF`/`KF_chiral` controls), replacing `b0_eq = 0` with `sum_{xi in B0\0} w_xi * p_hat(xi) <= delta`, minimizing `delta` via `highs-ipm` + dual cert cross-checked by `clarabel` `[EXT-CONIC]`.
  2. **`T2-Ribet-1` Quantitative Defect:** Pure `uint8 Z/256Z` slice-Gram evaluator on `I_367, I_1120, I_3686, I_12143, I_134705` (plus `C_5^4 KF/KF_chiral`, `C_5^6 I_3(f)` controls), computing `|R^{(S)} 1|_inf`, `max_res_over_bnd`, and `max_j leak_{S^c}` vs $\delta_n/n$.
  3. **Full-$n$ Rader-7 `||p||_2^2 <= 7^{-2n/3}` & $\Lambda_n$-Ball Falsifier:** Pure `Rader-7` 1D butterflies (`err ~ 2e-14`) running multi-start Frank-Wolfe / projected-gradient maximization of `||p||_2^2` over full unsymmetrized $\mathcal{P}_4$ (`2,401v`), $\mathcal{P}_5$ (`16,807v`), cyclic-shift-invariant $\mathcal{P}_4^{\mathrm{stat}}, \mathcal{P}_5^{\mathrm{stat}}$, AND the $\eta$-relaxed ball $\{\Lambda_n(p) \le e^{\eta n} - 1\}$ ($\eta \in \{0, 0.002, 0.005, 0.01, 0.02, 0.05\}$; controls: `C_5^{2,4}` `Rader-5`). *Remember A1 fix: do NOT assert finite-$n$ `||\mu_n||_2^2 > q^{-2n/3}` on `C_5^4` KF!*
- **(c) Runtime & cores:** `wick` `32` cores, `~10–25 min` (`RLT-3` `d=4` + `Rader-7` `n=5` multi-start). Local verifier: `< 5 s`, `1` thread, `N <= 343`.
- **(d) Falsifiable criteria:**
  - **`PASS`:** (i) $\frac{1}{n}\ln(1 + \delta_n^{\mathrm{RLT3}})$ stays flat or rises across `d=2 -> 3 -> 4` (while `= 0` on `C_5^2, C_5^4 KF/KF_chiral`), **AND/OR** (ii) `max ||p||_2^2 / 7^{-2n/3} <= 1.0000` on full $\mathcal{P}_4, \mathcal{P}_5$ with $\Phi(\eta) \ge 1.21 > \ln\vartheta_7 = 1.199262$ for some $\eta > 0$.
  - **`WOUND`:** `max ||p||_2^2 / 7^{-2n/3} <= 1.0000` at $\eta = 0$, but $\Phi(\eta) \le 1.199262$ already at $\eta \le 0.005$ on $n \le 5$ (keeps Regime A-I alive, forces pivoting Regime A-III away from $\Phi(\eta)$ to `A2` or `A3`).
  - **`KILL`:** ANY feasible point in full $\mathcal{P}_4$ or $\mathcal{P}_5$ exceeds `7^{-2n/3}` (`ratio > 1.0001`, verified independently in local verifier!) — **immediately kills** the universal `||p||_2^2 <= 7^{-2n/3}` Branch A conjecture! Likewise, $\frac{1}{n}\ln(1+\delta_n^{\mathrm{RLT3}})$ falling steadily toward `0` faster than $\varepsilon_n$ kills `A2`.
  - **`PIVOT`:** If `||p||_2^2 <= 7^{-2n/3}` dies at `n=5`, pivot Move 43 Branch A to `H_2/n` or `Track M` `E_{d,k}=0`; if it passes at `n=5`, extract its exact dual multiplier $\lambda_5 \in \mathbb{R}^{B_0^5}$ in `M43-A`.

#### `M41-C` — `Cay(S_7, S_{30})` Fine-Step Shift-Isolation & `H_9^{3,4}` $\mathbb{Z}_2^k$-Graded `odd-F_1` Scaling (`T1-A3`, `T1-B1`, `T3-2`, `T4-5`)
- **(a) Script paths:**
  - `wick`: `research/08_open_exploration/move41-frey-first-strike/m41c_cayley_s7_fine.c` (C99/OpenMP `.so`) + `m41c_h9_z2_graded.py`.
  - Local verifier: `verify/m41c_verify_duals.py` (exact primal/dual feasibility, zero-matmul `uint64` + Walsh–Hadamard butterfly check on `H_9^2` `81v` and `Cay(S_5, S_{12})` `120v`).
- **(b) Zero-matmul algorithm:**
  1. **`Cay(S_7, S_{30})` (`5,040v`):** Pack $p \in S_7$ into `uint32` (7 × 3-bit lanes), `adj` into `uint64[5040][79]`, tag $\sigma_7^{\pm 1}$ (`deg=0` in $N(\mathrm{id})$) with a 1-bit shift mask. Initialize **directly at the exact `K_8` clique dual** (`ub = 630.0`, `min_eb_grad = -1.0965`). Run **fine-step (`lr = 0.1/sqrt(it)` with cosine decay) shift-orbit PDHG / Lanczos** on BOTH `full (deg=30)` AND `noshift (deg=28)` control, certifying dual residual `< 1e-10`.
  2. **`H_9^3` (`729v`) & `H_9^4` (`6,561v`) $\mathbb{Z}_2^k$-Graded `odd-F_1`:** Pack `(m_mask, s_mask)` into `uint8[2]`, bucket `odd-F_1` pairs via `(m_u & m_w & (s_u ^ s_w)).bit_count() & 1 == 1`. Apply exact **Walsh–Hadamard / $\mathbb{Z}_2^k$ butterfly** (`+` / `-` integer shifts, `0` matmul!) to block-diagonalize `H_9^3` (`max block dim 125`) and `H_9^4` (`5` sector types `r=0..4`, `max block dim 625`, applying corrected per-factor `X_{14}` eigenvalues $+1$ on $e_{14}^+ \in V_+$, $-1$ on $e_{14}^- \in V_-$!). Solve both `odd-F_1`-only and full Schrijver to **`res < 1e-9`** (`[EXT-CONIC]` `CLARABEL`/`SCS` or zero-matmul Lanczos on reduced blocks).
- **(c) Runtime & cores:** `wick` `32` cores, `~10–30 min` (`Cay(S_7)` `~5 min`, `H_9^3` `< 2 min`, `H_9^4` reduced blocks `~15–25 min`). Local verifier: `< 3 s`, `1` thread, `N <= 120`.
- **(d) Falsifiable criteria:**
  - **`Cay(S_7, S_{30})`:**
    - **`PASS` (shift-gap universality):** Certified `vt'(full) <= 629.5` (`res < 1e-10`) while `vt'(noshift) == 630.0` (exact!).
    - **`KILL` (on universality beyond `q=5`):** Certified `vt'(full) == 630.0` with `min_eb_grad >= -1e-9` after fine-step convergence (proves `C_5^5`'s `3.33%` gap is `q=5`-specific).
  - **`H_9^{3,4}` `odd-F_1`:**
    - **`PASS` (asymptotic candidate alive):** Exact `res < 1e-9` confirms `rt_4 <= 3.30905` **AND** `k*(vt(H_9) - rt_k)` keeps growing past `k=3`'s `0.014010` (`k=4 >= 0.0179`).
    - **`WOUND`:** `rt_4 in (3.30905, 3.30945)` (sublinear growth; requires `k=5` or analytic lower bound).
    - **`KILL` (on `Conj T1-B1*`):** `rt_4 >= 3.3095` (matching `O(1/k)` collapse toward `3.313539`, retiring `odd-F_1` as an asymptotic separation mechanism).
  - **`PIVOT`:** If `H_9^4` `PASS`es, `M43` extracts the exact reduced-block Wedderburn dual family for all $k$ and tests lifting `odd-F_1` to a global co-homomorphism-monotone invariant.

---

### Move 42 — Second-Stage Follow-Up & Contradiction Sharpening (3 Tracks)

#### `M42-A` — `NPA-omega` / `B49` `W32.3` Complement Gate & `B16+B38+B39` Escape (`T1-B2`, `T4-4b`, `T4-4d`)
- **(a) Script paths:**
  - `wick`: `research/08_open_exploration/move42-frey-contradiction-sharpening/m42a_tracial_w323_b49.py` + `m42a_b46_gp_sweep.py`.
  - Local verifier: `verify/m42a_verify_b49.py` (`C_5`, `Cbar_7` `N=7`, `G_27` `N=27` sanity checks).
- **(b) Zero-matmul algorithm:**
  - Bitmask/ternary builder (`0` matmul in constraint assembly) for synchronous 3-color tracial `NPA-2` (`[EXT-CONIC]` `CLARABEL`/`SCS`, checking all `t`-coeffs = `0` vs `exp206/exp211`) on: (i) **`Cbar_7^2` (`49v`) & `Cbar_7^3` (`343v`)** (`W32.3` Complement Duality gate!), (ii) **`H_9^2` (`81v`, `alpha=10`)**, and (iii) **`Q_H^2` / `(Q_H^+)^2` (`2,401v`, if `M41-A` promotes it)**.
  - Fast `B46` open-interval check: evaluate `G_p` for $p \in (0, 0.1238182)$ on `C_7`, `Cbar_7`, `C_5`, `H_9`, `G_27`.
- **(c) Runtime & cores:** `wick` `32` cores, `~10–30 min` (`Cbar_7^2, H_9^2`: `< 2 min`; `Cbar_7^3`: `~10–25 min`; `B46` sweep: `< 1 min`). Local verifier: `< 5 s`, `1` thread, `N <= 49`.
- **(d) Falsifiable criteria:**
  - **`PASS`:** `alpha_qc(Cbar_7^d)^{1/d}` lands strictly inside `(2.109916, sqrt(5)]` (`W32.3` respected!), `alpha_qc(H_9^2) = 10` (`t`-coeffs = `0`), **AND** `alpha_qc(C_7^4) <= 119` (or `alpha_qc(Q_H^2) < 27.2145`) — promotes $\Theta_{\mathrm{tr}}$ (`Candidate 1`) as the active global Vrana point escaping `B16+B38+B39`!
  - **`KILL` (on $\Theta_{\mathrm{tr}}$ as `W32.3`-compatible Branch B point):** `alpha_qc(Cbar_7^d)^{1/d} > sqrt(5)` (violates `Cbar_7 <= C_5` since $\Theta_{\mathrm{tr}}(C_5) = \sqrt{5}$ — solver bug!) OR `alpha_qc(Cbar_7^d)^{1/d} <= 2.109916` with `alpha_qc(C_7^d)^{1/d} -> 3.3177` (collapses to $\vartheta$).
  - **`B46` side test:** `PASS` if any `p in (0, 0.1238182)` achieves `G_p(C_7) < 3.317667` while satisfying `G_p(C_7) G_p(Cbar_7) >= 7` and `G_p(C_5) >= sqrt(5)`; otherwise `KILL` (seals `B46` unconditionally for all $p > 0$).

#### `M42-B` — `M40A-1`-Corrected Multi-Fiber `Track M` & Tropical Karp `M_1` (`T2-M2*`, `T4-3B`)
- **(a) Script paths:**
  - `wick`: `research/08_open_exploration/move42-frey-contradiction-sharpening/m42b_trackm_multifiber.py` + `m42b_karp_multicoset.c` (C99/OpenMP).
  - Local verifier: `verify/m42b_verify_karp.py` (exact Bellman–Ford potential verification `w(u->v) + pi[u] - pi[v] <= lambda` using pure addition/comparison, `0` matmul!).
- **(b) Zero-matmul algorithm:**
  1. **`Track M` (`beta=1` vs `beta=100`):** `Rader-7` FISTA at `(6,5), (7,5), (8,5), (9,4), (9,5)`, **explicitly seeded with BOTH `I_367 × Unif(Z_7^{d-5})` AND `I_1120 × Unif(Z_7^{d-6})`**, measuring ratio strictly against **`max_{k <= m <= d} alpha_m * vt_7^{d-m}`** (per `M40A-1`!).
  2. **Tropical Karp `M_1` (`T4-3B`):** Build multi-coset `Q_H` / `Q_H^+` and `C_7^3`-fiber switching automata using `uint8` adjacency bitmasks; run exact Karp max-plus cycle-mean DP + exact Bellman–Ford dual potential $\pi$ certification.
- **(c) Runtime & cores:** `wick` `32` cores, `~15–30 min` (`d=9` `Rader-7` FISTA + multi-coset Karp DP). Local verifier: `< 2 s`, `1` thread, `N <= 500`.
- **(d) Falsifiable criteria:**
  - **`Track M`:** **`PASS` (`Conj T2-M3` alive / `Theta_mix` potential):** Any `beta=100` run (`E_{d,k} <= 1e-8`) beats `max_{k<=m<=d} alpha_m * vt_7^{d-m}` by a factor **growing** from `d=6 -> 9`. **`KILL` (on non-product multi-fiber coupling):** Ratio locks to `1.000000` (`+- 1e-5`) across all 5 `(d,k)` pairs (reduces `beta=inf` Track M to pure `alpha_m * vt_7^{d-m}` product floors).
  - **`Karp M_1`:** **`PASS`:** Certified `exp(mu_max) > 2.000000` (with explicit periodic fiber-switching cycle!). **`KILL` (sealed at memory depth):** Exact Bellman–Ford potential $\pi$ certifies `exp(mu_max) <= 2.000000` on all expanded states.

#### `M42-C` — Two-Scale Rader-7 Spectral Split, `T2-Ribet-3` Replica/3-Pt DFT & Sanitized `T4-2`/`T4-3A` (`T1-A1`, `T2-Ribet-3`, `T4-2`, `T4-3A`)
- **(a) Script paths:**
  - `wick`: `research/08_open_exploration/move42-frey-contradiction-sharpening/m42c_twoscale_slice_census.py` (`Rader-7` + `uint8 Z/256Z × Z/3Z` LUTs).
  - Local verifier: `verify/m42c_verify_census.py` (`I_10, I_33, I_367`, `C_5^4` `KF`/`KF_chiral`, `C_5^6` `I_3(f)`).
- **(b) Zero-matmul algorithm:**
  - On `I_367, I_1120, I_3686, I_12143, I_134705` (plus `I_1109`, `C_5^4 KF/KF_chiral`, `C_5^6 I_3(f)`, and random maximal IS baselines):
    1. Pure `Rader-7` butterflies compute exact **two-scale spectral weight split** $E_1 := \sum_{n_2=0} w_n|\hat{p}|^2$ vs $E_2 := \sum_{n_2>0} w_n|\hat{p}|^2$, `q_n(I_n)`, replica escape `max|rhat|_{B_0\setminus\{0\}}`, and 3-point DFT `z_3(\xi,\eta)` slack ratio `|z_3| / bound`.
    2. **Sanitized `T4-2`:** Compute `M_{U^2}(tau)` and **`Q_slice(tau)` projected strictly orthogonal to constant-coordinate characters of each $I_h$** at **both `tau = 0.5` AND `tau = 0.75`**, plus `E_fib(k=2,3,4)`.
    3. **Sanitized `T4-3A`:** `uint8 Z/256Z × Z/3Z` LUT census of `(C100/C101/C111, |E| mod 2, sum s_j mod 3)` + **coordinate-level 3-point independent-set** `w_j`-winding (`0` identically on `C_5`!) + $\mathbb{F}_2$ escape-parity rank.
- **(c) Runtime & cores:** `wick` `32` cores, `~5–15 min`. Local verifier: `< 3 s`, `1` thread, `N <= 367`.
- **(d) Falsifiable criteria:**
  - **`PASS`:** Slow shell $E_1 / (E_1 + E_2)$ rises monotonically across `I_367 -> I_134705` (pinpointing `R_phi` / `S1` target shell!), **AND/OR** sanitized `M_{U^2}`/`Q_slice` or coordinate-IS `w_j`-winding separates all 5 record sets cleanly from random maximal IS (with `C_5^4` `KF` control `E_1=E_2=0` and `w_j(IS) = 0`).
  - **`KILL` (per sub-hypothesis):** If sanitized `M_{U^2}(0.5)`/`Q_slice(0.5)` decays to the random baseline across `I_367 -> I_134705`, retire `T4-2` slice-descent; if record sets match random maximal IS on coordinate-IS `w_j`-winding & $\mathbb{F}_2$ escape rank, retire `T4-3A` as a Frey-object signature.

---

### Move 43 — Synthesis, Exact Dual Certification & Lean-4 Readiness Gate (3 Conditional Tracks)

| Track | Triggered By | Exact Zero-Matmul Deliverable & Script | Falsifiable `PASS` / `KILL` / `PIVOT` Criterion |
| :--- | :--- | :--- | :--- |
| **`M43-A` (Branch A Analytic Push)** | `M41-B` `PASS` (or `WOUND` with `RLT-3` `PASS`) | `move43-frey-cert-synthesis/m43a_branch_a_dual_cert.py` — Extract exact `Rader-7` dual multiplier $\lambda_5 \in \mathbb{R}^{B_0^5}$ (or relaxed `RLT-3` dual) from `M41-B` + `M42-C` slow shell $E_1$; test tensor-submultiplicative / hypercontractive ansatz on `C_7^{3..6}` vs `C_5^4 KF_chiral` & `C_5^6 I_3(f)` to draft a proof of `Phi(eta) > ln vt_7` (`S1`) or `delta_n^min/n >= c > 0`. | **`PASS`:** Explicit closed-form dual ansatz certifying `||p||_2^2 <= 7^{-2n/3}` (or `Phi(eta) > ln vt_7`) for all $n$ while **failing** on `C_5^4 KF_chiral` & `C_5^6 I_3(f)` -> advance to Lean 4 formalization proposal. **`KILL`/`PIVOT`:** No tensor-submultiplicative dual exists at $n=5,6$ -> pivot Branch A to `T2-Ribet-1` disjoint-slice route `A3`. |
| **`M43-B` (Branch B Exact Dual Cert)** | `M41-A`, `M41-C`, or `M42-A` `PASS` | `move43-frey-cert-synthesis/m43b_wedderburn_tracial_cert.py` — Rational/exact-interval dual verification (`res < 1e-12`, pure zero-matmul verifier) of whichever Branch B witness survived: (i) `H_9^4` Wedderburn `V_+(5) ⊕ V_-(4)` `odd-F_1` certificate + test lifting to a global co-homomorphism-monotone cone; (ii) `alpha_qc(C_7^4)` / `Q_H^2` / `(Q_H^+)^2` tracial `NPA-2` push (`S2 × S3`); or (iii) `Track M` `d=10` multi-fiber check if `Conj T2-M3` passed `M42-B`. | **`PASS`:** Exact verified dual cert showing `alpha_qc(C_7^4)^{1/4} < 3.317667` (with `W32.3` intact!) OR `odd-F_1` lifted globally past `B16+B38+B39` OR `Q_H^+` lower squeeze beating `4.94415`. **`PIVOT`:** If single-copy/low-power `alpha_qc` climbs toward `3.3177`, escalate tracial NPA level $k=2 \to 3$ (pure symmetry-reduced orbit blocks, zero finite-power trophy hunting). |
| **`M43-C` (Cross-Branch Unification & Lean-4 Packaging)** | Always run after `M43-A/B` | `move43-frey-cert-synthesis/m43c_unification_audit.py` — Re-score Section 2.5 Distance-to-Proof Scorecard; package **only** proved landmark theorems (`T1-A2` cubic Galois, `Q_H^+` co-normal-product identity, `Cay(S_7, S_{30})` exact `K_8`, `T3-STRESS` `I_m(f)`, `T2-M2*`, plus any Move 41–43 breakthrough) into Lean-4 theorem specs — **never touching `ShannonC7/` without explicit user authorization**. | **`PASS`:** Complete self-contained spec with `0` unverified assumptions and `0` AST violations, ready for Convocation 11 or authorized Lean-4 certification. |

---

## Section 4 — Dead-Paths & Anti-Circularity Guardrails (DO NOT TOUCH in Moves 41–43)

Moves 41–43 **MUST NOT** re-enter, assume, or spend compute on any path below:

1. **Killed Literal Claims (A1 Overrides):**
   - **NO** strong-product co-homomorphism $\overline{K}_7 \boxtimes Q_H \le C_7^{\boxtimes 3}$ (FALSE — always use lexicographic **$Q_H[\overline{K}_7] \le C_7^{\boxtimes 3}$** and state blowup-homogeneity explicitly!).
   - **NO** `X_0(Cbar_7)[0,3] = -0.07928` (FALSE — `|d|=3` is an edge of $\overline{C}_7$; `X_0(Cbar_7) \ge 0` already!).
   - **NO** uniform `(-1)^r` parity sign-flip law for `odd-F_1` on $V_+^{\otimes(k-r)} \otimes V_-^{\otimes r}$ (FALSE at `k=2, r=1` — use exact per-factor eigenvalue $\pm 1$ on $e_{14}^\pm$).
   - **NO** missing $\vartheta_q$ factor in `T2-Ribet-1(4)` (exact: $\frac{\vartheta_q}{q} p_1$, never $\frac{1}{q} p_1$) and **always** cite `c7_new_math` Cycles 4, 7, 10.
   - **NO** unconditional `W32.3` ($\Phi(\overline{C}_7) \le \sqrt{5}$) on all of $\Delta(\mathcal{G})$ (restrict strictly to $\Delta_{C_5}(\mathcal{G})$; unconditionally only $\Phi(\overline{C}_7) \le 7/3$).
2. **Killed Mathematical Traps & False Calibration Rules:**
   - **NO** fixed-$k$ shift-stationary cylinder entropy $H(\mu_\infty^{(k)})/k \to \ln\vartheta$, conditional entropy $h_k \le \ln\vartheta$, periodicity, linear subgroup, or local Fourier-peak assumptions in Branch A (all **killed** on `C_5` by `KF_chiral` and `I_m(f)`!).
   - **NO** evaluating collision floors on shift-averaged autocorrelations `||m_shift(mu_pair)||_2^2` (`0.463x` on `C_5^4` KF) or asserting finite-$n$ `||\mu_n||_2^2 > q^{-2n/3}` at $n < 37$ (`0.819x` on `KF`, `0.906x` on `KF_chiral`, `0.893x` on `I_3_block`).
   - **NO** unscoped `Q_slice` (must project out constant-coordinate characters!) and **NO** assuming `M_{U^2} = 1.0` universally on keyed-flat $C_5$ (fails on `KF_chiral`, `I_3(f)`, `tau >= 0.6`).
   - **NO** raw `w_j` 3-point cocycle as a `C_5` vs `C_7` separator (nonzero `5,000` times on `C_5^4` KF — restrict to coordinate-level 3-point independent sets!).
   - **NO** `Track M` benchmarking against $\alpha_k \vartheta_7^{d-k}$ (always benchmark against **$\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$** per `M40A-1`!).
   - **NO** expecting `vt'(C_q^{qm}[T_{U_q}])` to beat $\vartheta(C_q)$ asymptotically (killed by `T3-1a`).
   - **NO** sign-rank (`<= 3` trivially), skew-symmetric `minrk` (collapses to `B16`), finite-level operator-system cb/Haagerup quotient norms (`Prop T1-B2-NoGo`), or tropical diagonal-fit rank (`Thm P4-W3.4`).
3. **Closed Buckets & Operational Guardrails:**
   - **NO** re-running closed `B16` (submodular rank), `B20–B22/B25–B27/B41–B42/B45` (finite $u_1$-face relaxations / fixed-$k$ Lasserre), `B38/B39` (cone sandwiches / finite positive-map families), `B44` (coupled $\vartheta_3^{S_3}$), or `B51` (`IDel` collapse).
   - **NO** incremental finite-power lower-bound trophy hunts (`C_7^9`, `C_7^{10}`, `Q_H^4`, bigger Track W `P*` powers).
   - **NO** matmul violations (`0` AST violations required everywhere), **NO** edits to `ShannonC7/`, `papers/`, `RESULTS.md`, or read-only campaigns, **NO** arbitrary limits or quit talk.

---

_Prepared by Chair A2 · Convocation 10 · Ready for immediate execution of Moves 41–43._
