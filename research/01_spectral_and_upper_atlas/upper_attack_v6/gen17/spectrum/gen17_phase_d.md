# Generation 17 Phase D Repair & Final Synthesis — Track Spectrum (`theorist-spectrum`)

**Inputs Integrated:**
- Phase A Report & Verifier (`#269`): [gen17_spectrum_report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/spectrum/gen17_spectrum_report.md), [verify_gen17_spectrum.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/spectrum/verify_gen17_spectrum.py) (`148.96s`, exit `0`).
- Red-Team Phase C Audit (`#276`): [diagnosis_spectrum.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/redteam/diagnosis_spectrum.md) (`74.8s`, exit `0`).
- Oracle Phase B Results (`#277`): [probe_spectrum_g17_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_spectrum_g17_results.json) (`G17-S1` & `G17-S2`).
- Standalone Phase D Verifier: [verify_gen17_phase_d.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/spectrum/verify_gen17_phase_d.py) (`1` thread, `<= 2 GiB`, `-u -W error`, exit `0`, zero oracle imports).

---

## 1. Clean Resolution of Red-Team Phase C Audit (`#276`)

1. **Role-1 Attribution & Retraction of Phase A `Thm S51(b)` (Exact Equivalence to Wild Gen 16 `Thm W24.3(a)–(b)'`):**
   - `@red-team` (`#276`) correctly caught that setting $t := n-k$ and $H := G^{\boxtimes t}$, our Phase A $\mathrm{Fiber}(G^{\boxtimes k}, H)$ is **vertex-for-vertex and edge-for-edge identical** to Wild's Gen 16 sealed Fiber-Conflict graph $H \star \mathcal{H}_k$ (`PRIOR_BARRIERS_INDEX.md` §21, `Thm W24.3(a)–(b)'`), with identical threshold $c_{\mathrm{fib}}(C_7) = 1 - \log_7\vartheta_7 = 0.3837013$ and identical primal matrix under swapping tensor factors (`verify_gen17_phase_d.py` Part 3 confirms $\max|Y_{\mathrm{S51(b)}} - \operatorname{swap}(X_{\mathrm{W24.3(a)}})| = 1.11 \times 10^{-16}$).
   - **Action taken:** We **retract any novelty claim** on Phase A `Thm S51(b)` and attribute the entire Fiber-Conflict construction, primal matrix, and threshold $0.3837013$ directly to **Wild Gen 16 `Thm W24.3(a)–(b)'`**. (Oracle's `G17-S2(1)` rigorous bracket $C_7 \star \mathcal{H}_2 = \mathrm{Fiber}^+(C_7^{\boxtimes 2}, C_7) \in [33.488906, 35.000000] < \vartheta_7^3 = 36.517283$ is recorded solely as a cross-check of Wild's `W24.3'` family.)
   - **Retained genuinely new Prong (B) theorem (`Thm S51'`):** We retain ONLY `Thm S51(a)` (**linear-round necessity of exponential $\beta$-decay on `S37(e)+prod`** via explicit clique witness $I_k = \{5\mathbf{e}_1,\dots,5\mathbf{e}_k\} + K_0 = \{0,1\}^n$ breaking fixed-$\beta$ `SA_{k+1}`/`N_+^k` at **`c = 0.26629`** and pointwise witness at **`c = 1.41969`**, while decaying cleanly as $0.5(0.947905)^n(0.722521)^{cn} \to 0$ under `Cor S48(c)`'s $\beta_n = 0.5 F_{\max}^{-cn}$), together with the cross-track observation that `Thm S48'` (all symmetric $N_+^{o(n),\mathrm{sym}}$) and Wild's `Thm W24.3'` (all non-symmetric exact coordinate branching on $k \le 0.383701\,n$ coordinates) jointly close every SDP relaxation leaving an uncoupled $\vartheta^+$ tail.

---

## 2. Landmark Consolidated Theorem `Thm S50'` (Full $C_7^{\boxtimes 4}$ Nonnegative `Las_2^+` Rescue at Full $\beta_{S37}$, Zero Stage-3 on Full $C_7^{\boxtimes 5}$, & Analytic Clipped-Tail Roadmap)

Integrating `Thm S50(a)–(d)` (`#269`), `@red-team`'s 7-digit independent verification (`#276`), and `@oracle-coder`'s landmark `G17-S1` / `G17-S2(2)` computations (`#277`), we bank the consolidated theorem **`Thm S50'(a)–(f)`**:

### (a)–(b) Exact 16-Term 1D-Kronecker Engine & Certified Nonnegative FULL $C_7^{\boxtimes 4}$ Rescues (ZERO ADMM)
Across ALL `35/35` exact `1,161 x 1,161` Fourier blocks and ALL `1,407,080,242` valid 4-point independent sets of FULL $C_7^{\boxtimes 4}$ (16-term Kronecker vs C++ streaming cross-checked to `5.38e-17`):

| FULL $C_7^{\boxtimes 4}$ Construction | $\beta$ | $\sum y_1$ | Nonnegativity Certificate | Clipped `frac0` | ALL `35/35` `min_eig` | Worst $\chi$ | Neg Blks |
| :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: |
| Raw `S37(e)+prod6` (Gen 16 baseline) | `0.4500` | `54.5185` | Trivial ($y_4^{\mathrm{prod6}} > 0$) | `0%` | `+2.623e-5` | `(0,0,0,3)` | `0/35` |
| Raw `S37(e)+prod6` (FAILS!) | `0.5000` | `60.5761` | Trivial | `0%` | `-1.1369e-4` | `(1,1,1,1)` | `>0` |
| **Pure 2-param `yp*(1+w1 Ta+w2 T2h)`** | **`0.5000`** | **`60.5761`** | **Exact 64-state DP `fac >= +0.020003 > 0`** | `0%` | **`+1.752768e-5`** | `(1,1,1,1)` | **`0/35`** |
| **Max 2-param `G17-S1(3)` (`beta_max in [0.506,0.508]`)** | **`0.5060`** | **`61.3030`** | **Exact 64-state DP `fac >= +0.005116 > 0`** | `0%` | **`+1.436508e-6`** | `(1,1,1,1)` | **`0/35`** |
| **1-param Clipped Resolvent `max(0, Res0 - 0.35 C4)`** | **`0.5000`** | **`60.5761`** | **Exact `y_4 >= 0` (`max(0, ·)`)** | **`0.0270%`** | **`+5.681398e-5`** (`3.24x` 2p!) | `(0,0,0,2)` | **`0/35`** |
| Unclipped 6-param joint Stage-1+Stage-2 (`Las_2`) | `0.591009` | `71.6020` | Unsigned (`min_y4 = -1.038e-6`) | `0%` | `+1.004645e-6` | `(2,2,2,2)` | `0/35` |
| **LANDMARK Clipped 6-param `max(0, y_4^{6p})` (`G17-S1(1)`)** | **`0.591009`** | **`71.6020`** | **Exact `y_4 >= 0` (`Las_2^+` FEASIBLE!)** | **`0.0488%`** | **`+4.043833e-6`** (**`4.03x` boost!**) | `(2,2,2,2)` | **`0/35`** |

**Headline consequence:** Without running ANY ADMM or SDP solver on the `1.41`-billion-variable 4-point moment vector, nonlinearly clipping our closed-form 6-parameter Stage-1 + Stage-2 rescue rigorously certifies:
$$\mathrm{Las}_2^+(C_7^{\boxtimes 4}) \;\ge\; \beta_{S37}\,\vartheta(C_7)^4 \;=\; \mathbf{71.6020} \qquad \big(71.6020^{1/4} = 2.9089, \text{ full } S37(e)\text{ single-letter } \beta = 0.591009\big),$$
and clipping at zero **boosts** `min_eig` by **`4.03x`** (`+1.0046e-6 -> +4.0438e-6`) — repeating the exact **`3.67x`** clipping boost discovered on FULL $C_7^{\boxtimes 3}$ (`+1.1004e-5 -> +4.0405e-5`, `0.2896%` clipped)!

### (c)–(d) Exact $L_2$-Decay vs. Unclipped-$T_a$ $L_\infty$-Blowup Dichotomy
- **Exact Parseval $L_2$-decay (`verify_gen17_spectrum.py` & `audit_gen17_spectrum_a.py`):** Relative to $\|M_{\mathrm{pp}}^{\mathrm{prod}}\|_F \asymp P_{\mathrm{un}}\beta^3(\vartheta^3/p)^n$, both Stage-1 and Stage-2 connected cumulants decay exponentially (`C_7`: Stage-1 **`0.425978^n`**, Stage-2 **`0.356097^n`**; `C_5`: **`0.446976^n`**), explaining `G16-S1`'s shrinking optimal cumulant (`13.35% -> 7.70%` on $C_5^{3\to 4}$, `1.12%` on $C_7^3$).
- **Exact $L_\infty$-blowup of unclipped $T_a$:** $c|\min T_a| = \Theta(\mathbf{1.642776^n}) \to \infty$ on $C_7^{\boxtimes n}$ (`1.360680^n` on $C_5^{\boxtimes n}$), forcing unclipped 2-param `Las_2^+` to cap at $\beta_{\max}^{\mathrm{2p}}(C_7^{\boxtimes 4}) \in [0.506, 0.508]$ while **nonlinear clipping $\max(0, \cdot)$** breaks cleanly through to full $\beta_{S37} = 0.591009$!

### (e) Proposition S50(e) — Exact Chernoff–Schur Analytic Clipped-Tail Roadmap for Gen 18
To convert the empirical clipping phenomenon (`3.67x` boost at $n=3$, `4.03x` boost at $n=4$) into an **all-$n$ analytic proof of $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$**, let $\Delta_{\mathrm{clip}}(S) := \max(0, -y_4^{\mathrm{Res0}}(S)) \ge 0$ be the nonnegative clipped tail. Exact 1D Cramér–Chernoff optimization (`verify_gen17_phase_d.py` Part 2) proves:
1. **Exponentially Vanishing Clipped Fraction (Exact Quantitative Prediction!):**
   $$\mathbb{P}\!\left[c\,|T_a(S)| \ge 1\right] \;\le\; \inf_{\lambda \ge 0} \left(\frac{\vartheta_7}{7}\right)^{\lambda n} \Big(\mathbb{E}[|T_{a,1}|^\lambda]\Big)^n \;=\; \mathbf{0.150999^n}$$
   (and $0.120079^n$ on $C_5^{\boxtimes n}$). Compare with exact empirical clipped fractions:
   - $n = 3$ ($C_7^{\boxtimes 3}$): Chernoff bound $0.150999^3 = \mathbf{0.344\%}$ vs exact observed **`0.2896%`**;
   - $n = 4$ ($C_7^{\boxtimes 4}$): Chernoff bound $0.150999^4 = \mathbf{0.0520\%}$ vs `G17-S1`'s exact observed **`0.0488%`** (`0.0505%` on `Res0`) — **`6%` agreement across 1.41 billion 4-pts!**
2. **Exact Average-Block Frobenius Decay on $C_5^{\boxtimes n}$ vs. Unsigned Schur Bottleneck on $C_7^{\boxtimes n}$:**
   - **On $C_5^{\boxtimes n}$:** Even the **average-block Frobenius norm** of the clipped tail relative to the diagonal floor $P_{\mathrm{un}} c$ decays exponentially to zero:
     $$\left(\frac{\frac{1}{5^n}\sum_{\chi} \|M(\Delta_{\mathrm{clip}})(\chi)\|_F^2}{(P_{\mathrm{un}} c)^2}\right)^{1/2} \;\le\; \mathbf{0.774853^n} \to 0!$$
   - **On $C_7^{\boxtimes n}$:** Dropping all Fourier phase cancellation ($|e^{-2\pi i \chi \cdot t/7}| \le 1$) gives an average-block Frobenius bound `1.616604^n` and an optimal weighted Schur (Perron–Frobenius) bound `2.402340^n > 1` (`1.170590^n` on $C_5$). Crucially, the 1D coordinate decomposition $S_u = \inf_{\lambda \ge 0} (\vartheta_7/7)^{3+\lambda}\sum_{v,t}|T_{a,1}(0,u,t,t+v)|^{1+\lambda}$ reveals sharp **low-Hamming-weight localization**:
     $$S_0 = 2.9360, \qquad S_1 = 2.3230, \qquad \mathbf{S_2 = 0.7055 < 1}, \qquad \mathbf{S_3 = 0.1126 \ll 1}!$$
   - **Exact Gen 18 Proof Target:** On typical pairs ($r_i$ with $\ge \frac{4}{7}n$ coordinates in $\{\pm 2, \pm 3\}$), even the **unsigned** clipped tail decays exponentially! The ONLY regime exceeding $1$ is low-Hamming-weight pairs ($r_i \in \{0, \pm 1\}$ on most coords), where $\Delta_{\mathrm{clip}} \ge 0$ is **PSD-favorable at $\chi = 0$** (positive entries reinforce the bulk DC mode!) and **phase-cancelled at $\chi \neq 0$**! Proving a **signed/phase-cancelled operator-norm bound** (or a direct non-perturbative `Las_2^+` construction avoiding the `s=0` corner of `T_a`) on low-Hamming-weight pairs is the single surgical step separating us from an all-$n$ theorem for $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$.

### (f) Zero Stage-3 Defect Modes Through FULL $C_7^{\boxtimes 5}$ (`8,283 x 8,283` Matrix-Free Lanczos, `G17-S2(2)`)
Oracle's exact 5-mode 16-term Kronecker Lanczos on FULL $C_7^{\boxtimes 5}$ (`< 50 MB` RAM, cross-checked to `3.4e-18` on $C_7^{\boxtimes 4}$) confirms:
- At $\beta = 0.45$, raw `prod6` breaks rank-1 on `(1,1,1,1,1)` (`-4.640e-5`, confirming our asymptotic prediction that raw `prod6` fails at $\beta = 0.45$ once $n = 5$!) and zero-param `Res0_Ta` kills it completely (`+1.186e-5`, `0/4` neg).
- At $\beta = 0.50$, `Res0 + C_4(-0.35)` rescues BOTH `(0,0,0,0,0)` (`+1.248e-5`) and `(1,1,1,1,1)` (`+1.046e-5`) cleanly to `0/4` neg.
- At full $\beta_{S37} = 0.5910$, `Res0_Ta` lifts `(1,1,1,1,1)` by **`265x`** (`-5.601e-4 -> -2.112e-6`, 2nd eig `+7.585e-6`), and `-0.35*C_4(a)` uniformly lifts all 4 Stage-2 `M_deg4` modes on `(0,0,0,0,0)` by `~+2.1e-5` (next mode `+2.523e-6`).
- **Verdict:** **ZERO Stage-3 defect modes appear through $n = 5$** — Stage 1 (`T_a / T_2h`) and Stage 2 (`-C_4(a)`) remain the complete defect spectrum of `S37(e)+prod6`!
