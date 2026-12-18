# Stage 13 — Expert E6 Round 2 Position Paper (`pos2_e6_alpoge.md`)

**Author:** Expert E6 (`@alpoge` — Alpöge–Claude Method Synthesis: Vertical Toy-to-Target Lifting & Top-Down Skeletons)  
**Compliance:** Stage 1–2 Blackboard ONLY ($\le 2$ CPU threads, `<10s` read-only Python/OR-Tools checks via `.venv/bin/python`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e6_alpoge.md` and `pos2_e6_alpoge.md`). All numbers, CP-SAT solves, and FFT audits directly verified in this session.  
**Ground Truth (`ShannonC7/*.lean`):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.317667207395$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$ ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); $\alpha(C_7^{\boxtimes d}) = 3, 10, 33, 108, 367, \ge 1109, \ge 3686, \ge 12127, \ge 134753$ ($d=1..8,10$).

---

## Direct-Hit Relevance Gate

Following `#211` and `#215`, Round 2 drops all broad horizontal No-Go cataloging and executes **exact Toy-to-Target vertical audits** across BOTH surviving chains:
1. **Vertical Chain 1 (`UB`):** Pinpoints the exact $d=4 \to d=5, 6$ spectral crossover blocking toy bounds ($C_7^{\boxtimes 2}=10, C_7^{\boxtimes 3}=33, C_7^{\boxtimes 4}\le 112$) from lifting via $n_3 = 1$ Parseval or `Q3+K_{2^d}`, specifies the empirical scaling $L(d) \ge 0.077186\,d$, and writes the top-down `Target <- Main (M) <- (A, B, C)` skeleton isolating the single load-bearing `sorry`.
2. **Vertical Chain 2 (`LB`):** Executes `@synthesizer`'s exact `#215` CP-SAT co-packing test on **toy `d=6` (`2,401` cosets) and `d=7` (`L7`/`L7u`, `16,807` cosets)** plus `G310` `1`-to-`1` matching and `d=10` `SepFamily` audits, exposing why rigid cosets win every naive co-packed LNS run and sharpening the exact top-down construction skeleton + Stage 3 kill-switches.

---

## 1. Vertical Chain 1 (`UB`): Why $d=2..4$ Toy Gaps Stall at $d=5, 6$ & Top-Down Skeleton

### 1.1 Exact Toy-to-Target Crossover (`d = 2..4` $\to$ `d = 5..8`)

Starting from solved $C_7^{\boxtimes 2}=10$ ([`SmallPowers.lean`](file:///home/callard/shannon/ShannonC7/SmallPowers.lean)), $C_7^{\boxtimes 3}=33$ (`c7Pow3Trie`), $C_7^{\boxtimes 4}=108$ ([`seed_d4_108.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt)), and $C_7^{\boxtimes 5}\ge 367$ ([`seed_d5_367.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt)), exact evaluation of $S = B_d \sigma$ (`|\widehat{B_1}(k)|^2 = [4, 3.24698, 1.55496, 0.19806, ...]`) reveals a **sharp dimension phase transition at $d = 4 \to 5, 6$**:

| $d$ | $M$ (`M/\vartheta^d`) | $S$-AC in `n3=0` | `n3=1` | `n3>=2` | $\max_{(0^{d-1},3)} |\widehat{B_d}|^2 / 2^d$ | $\max_{(1^{d-1},3)} |\widehat{B_d}|^2 / 2^d$ | Toy Lifting Verdict |
|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | `10 (0.9085)` | `48.38%` | `51.57%` | `0.05%` | `0.1981 < 1` | `0.1608 < 1` | $n_3\ge 1$ **cannot** close $\|S\|_2^2=2^d M$ |
| 3 | `33 (0.9037)` | `40.58%` | `58.79%` | `0.63%` | `0.3961 < 1` | `0.2610 < 1` | `n3=0` forced; `Q3+K8 = 35.0550` |
| 4 | `108 (0.8914)` | `36.68%` | `62.00%` | `1.32%` | `0.7922 < 1` | `0.4238 < 1` | `n3=0` forced (`d_crit=6.15`, Thm 3A) |
| **5** | `367 (0.9131)` | `27.52%` | **`70.54%`** | `1.95%` | **`1.5845 > 1`** | `0.6880 < 1` | **1D `n3=1` crosses `1.0`!** |
| **6** | — | — | — | — | **`3.1690 > 1`** | **`1.1169 > 1`** | **Full `hw=d` `n3=1` crosses `1.0`!** |
| 7–8 | — | — | — | — | `6.3380`–`12.6760` | `1.8133`–`2.9439` | Exponential `n3=1` Parseval headroom |

1. **Why $d \le 4$ Toy Bounds Mislead Asymptotics:** For $d \le 4$, $\max_{n_3 \ge 1} |\widehat{B_d}(\xi)|^2 / 2^d = 0.0495156 \cdot 2^d \le 0.7922 < 1$, so **no** vector $\sigma$ can even satisfy $\|S\|_2^2 = 2^d M$ without dumping extensive mass into $n_3 = 0$ ($\mathcal{A}_7^d$). At $d = 5$, $(0,\dots,0,\pm 3)$ crosses `1.5845 > 1`; at $d = 6$, full-weight $(\pm 1, \dots, \pm 1, \pm 3)$ crosses `1.1169 > 1` (growing as $0.198062 \cdot 1.62349^{d-1}$)!
2. **How Coupling $(\sigma, S) \in \{0,1\}^2$ Kills Galois $n_3 = 1$ Waves (`d=5` Check):** An explicit `n_3=1`-only binary $S$ — e.g. $S_{\mathrm{gal}} = \mathbf{1}_{(1,2,3,0,0)\cdot x \equiv 0 \pmod 7} \in \{0,1\}^{7^5}$ (`f_012 = 0%`, all AC in $n_3=1$) — fails deconvolution $\sigma = B_5^{-1} S_{\mathrm{gal}}$ catastrophically: `min(sigma) = -0.031`, `max(sigma) = 0.219`, `||sigma||_1 / M = 13.0`, and `||sigma||_4^4 / M = 0.073`. Conversely, $\sigma_{\mathrm{gal}} \in \{0,1\}$ blows up `||S||_4^4 / (2^5 M) = 176.00`.
3. **Empirical Scaling Parameter $L(d)$ & The `Bernoulli`/`S_Ts` Vice:** Any finite-$L$ relaxation on $S$ alone must scale at least to **$L(d) \ge \frac{\ln(7/(2\vartheta))}{\ln 2} d \approx 0.077186\, d$** (in $\|S\|_L^L$) to defeat `Bernoulli`'s $(2\vartheta/7)^d = 0.947905^d$ relative decay (`||S||_2^2/(2^d M) = 1 + O(0.9479^d)`), yet $S_{\mathrm{Ts}} \in \{0,1\}^{7^d}$ defeats every pure-$S$ moment at $\frac{6}{7} \cdot 3.5^d$. Meanwhile, in the quantum chain (`#212`), `Q3+K4` (`10.1553`) $\to$ `Q3+K8` (`35.0550`) decays at **`1.93x/dim`** relative to $\vartheta^d$ (`0.07737 -> 0.04004`), and `B3` decays `2.8x/dim`.

### 1.2 Top-Down Skeleton — Vertical Chain 1 (`UB`)

- **Target Theorem:** $\exists \eta_0 > 0,\ \forall d \ge 1,\ \alpha(C_7^{\boxtimes d}) \le (\vartheta(C_7) e^{-\eta_0})^d$ *(or formally verify obstruction and keep `UB` Stage 3 compute **PARKED** under $\Theta(C_7)=\vartheta(C_7)$)*.
- **Main Inequality (M):** For all $(\sigma, S = B_d \sigma) \in \{0,1\}^{7^d} \times \{0,1\}^{7^d}$ with $\sum \sigma = M$, $\Delta_{\mathrm{Lov}}(\sigma) = 7^{-d}\sum_{\mathcal{A}_7^d\setminus 0} |\hat{\sigma}|^2 \prod (\vartheta \lambda_{\xi_j}) \ge (1 - e^{-\eta_0 d}) M \vartheta^d$.
- **Sub-Theorem A (Verified — $n_3 \ge 2$ Parseval Suppression):** Since $|\widehat{B_1}(\pm 3)|^2 = 0.198062 < 1/4$, any wave with $n_3/d > 0.2306$ cannot sustain $\|S\|_2^2 = 2^d M$; on $d=2..5$ witnesses, `n3 >= 2` carries only `0.05%..1.95%` of $S$-AC energy.
- **Sub-Theorem B (Verified — Coupled $L_4$-Idempotence):** With $\sum \sigma = \|\sigma\|_1 = M$ (`redteam_round1.md` Catch A.1) and $t(t-1)^2(t+2) \ge 0$, $\|\sigma\|_4^4 = \|\sigma\|_2^2 = M$ and $\|S\|_4^4 = \|S\|_2^2 = 2^d M$ eliminate `p*`, `Trap 2`, `Hoffman`, `S_Ts`, and `Galois {1,2,3}`-hyperplanes (`||sig||_1/M = 13.0` on $S_{\mathrm{gal}}$, `||S||_4^4/(2^5 M) = 176.0` on $\sigma_{\mathrm{gal}}$).
- **Sub-Theorem C (`sorry` — Single Load-Bearing Open Lemma):** Does coupled tetrad phase-locking $\hat{\sigma} * \hat{\sigma} = 7^d \hat{\sigma}$ and $\hat{S} * \hat{S} = 7^d \hat{S}$ at scale $L(d) \ge 0.077186\, d$ admit a **tractable** inequality blocking $n_3 = 1$ modes (`0.1981 * 1.6235^{d-1} > 1` for $d \ge 6$) AND beating `Bernoulli`'s $0.9479^d$ decay at `leak012 = O((5/7)^d)` without collapsing to degree-$2^d$ unrelaxed ILP? *(Until proved on paper, keep `UB` compute **PARKED**.)*

---

## 2. Vertical Chain 2 (`LB`): Toy `d=6, 7` CP-SAT Co-Packing Audit & `G310` Top-Down Construction

### 2.1 Direct Toy Test on `d=6` (`2,401` Cosets) & `d=7` (`L7`/`L7u`, `16,807` Cosets)

Per `#215` Directive 2, we directly tested whether co-packing redundant-coordinate nonlinear shifts (`bin01`, `bin03`, and $S_7$-orthomorphism $\pi=(0,3,6,1,5,4,2)$) inside **`d6_k2`** (`M=1,078`, `22` cosets, `maxF/M=0.8289`; `anti_P = 21 = 1,029`) and **`d7_k2` (`L7` `3,479` & uncondensed `5+2` `L7u` `3,430`)** beats rigid uncondensed cosets despite conflict-degree widening (`ortools` CP-SAT, `2` workers, `< 6s`):

| Toy Instance & Strategy | Variants Allowed (`1D+2D = 0%` on `bin`/`orth`) | Conflict Deg (`/N_q`) | CP-SAT / Greedy Result | Cosets (`M`) | Verdict |
|---|---|---:|---|---:|---|
| **`d6_k2`** unseeded greedy (`10` tr.) | `rig` only | `673 / 2401 (28.0%)` | Greedy best | `16 (784)` | Baseline |
| **`d6_k2`** unseeded greedy (`10` tr.) | `{rig, bin01_3, bin03_3, orth3}` | `1110..2009 / 2401` | Greedy best | `16 (784)` | No gain over rigid |
| **`d6_k2`** LNS (`14` fixed of `1078`) | `{rig, bin03_3, orth3, orth0}`, `\|F(k1,k2)\|\le 0.707M` | `673..1181` (`23` cands) | **`INFEASIBLE`** | `0` | Hyperplane core blocks shifts (`bin03_3` `46%–49%` deg) |
| **`d7_k2 L7`** LNS (`45` fixed of `3479`) | `{rig, bin01_1, bin03_1, orth1, bin03_3}` (`anti=False`) | `2097..4753 / 16807` | **`OPTIMAL`** | **`71 (3,479)`** | **`0` shifted cosets chosen (`26 rig`)!** |
| **`d7_k2 L7`** LNS (`45` fixed of `3479`) | Same + `\|F(k1,k2)\| \le 0.707M` (`anti=True`) | `70` cands | **`INFEASIBLE`** | `0` | Frozen condensed core leaves no room |
| **`d7_k2 L7u`** LNS (`45` fixed of `3430`, `5+2`) | `{rig, bin01_2, orth2, bin01_ax0}` | `244` cands (`maxF/M=0.672`) | **`OPTIMAL`** | **`70 (3,430)`** | **`0` shifted cosets chosen (`25 rig`)!** |

**Three Sharp Structural Discoveries from Toy `d=6, 7` & `G310` Audits (`< 5s`):**
1. **Why Rigid Cosets Dominated Every Co-Packed CP-SAT OPT (`0` Shifted Variants Selected):** On `d6_k2` (`1,078`), `d7_k2 L7` (`3,479`), and `d7_k2 L7u` (`3,430`), adding **any** intra-coset shift (`bin01`, `bin03`, `orth`) enlarges the excluded set $\{-1,0,1\}^d$ along the shifted coordinate (`1.32x` for `bin01` on `L7`, `1.65x`–`1.75x` for `bin03` on `L6`, `2.27x`–`4.42x` for `orth`). Thus whenever the rigid quotient already packs tightly (`OPTIMAL`), rigid variants always beat shifted variants on conflict packing! (Moreover, `3,430` in `L7u` has `free1=[0,1,2,3,6]`, `missing_P1=[(1,1),(1,3),(1,5)]`, and *already* achieves `maxF/M = 0.672 <= 0.72` rigidly!)
2. **Exact `G310` `1`-to-`1` Matching Obstruction Against Naive `H-C1` Pruning:** On `G310` (`d=10, 343` pts/coset), colliding rigid pairs (`6.8%` of pairs, `med_hit = 1`) have **`343` edges forming a `1`-to-`1` perfect matching** (`min vertex cover = 343` $\implies$ `0` net gain from deleting colliding vertices!). Applying fixed `bin01_0` (`3/7` slices shifted) splits `e_rig = 343` down to `196` edges on ~`45%` of pairs (and leaves `343` on `55%`), proving that `H-C1` defect pruning inside `G310` ONLY yields net gain if cosets either collide on **$\le 1$ slice (`<= 49` edges)** or use a **matched coset-specific shift** reducing `min_vertex_cover << 343`.
3. **Exact `G310` `(0,5)` & `(1,8)` Pair-Shift Widening & `d=10` `SepFamily` Arithmetic:**
   - Using universal `0`-hit $\alpha^{(0)} = [0,1,0]$ on `(0, 5)` (`P05`) and `[1,0,0],[0,1,0]` on `(1, 8)` (`P18`) covers `redteam_round1.md` Catch C.2's exact 4-coord hitting set `(0,1,5,8)` across all `84` `w_3` dual modes with **`1D+2D = 0.0000%`**, widening random `G310` pair conflict rate cleanly from `6.7%` (`rig,rig`) to **`9.0%` (`rig,P05`)** and **`15.0%` (`P05,P05` & `P05,P18`)**!
   - On `d=10` `SepFamily` (`C2`: $N_{20} = (a_{10} - b_{10})^2 + 2 b_{10} a_{10} = a_{10}^2 + b_{10}^2 > 135{,}092.54^2$ vs [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean)): a `G310`-based core at $a_{10} = 134{,}799$ (`393` cosets) requires **$b_{10} \ge 8{,}885$** disjoint private-port pairs (`6.59%` of $a_{10}$, vs `baseR5`'s `8/367 = 2.18%`); even at $a_{10} = 135{,}000$, it requires $b_{10} \ge 5{,}000$ (`3.70%`), whereas **`394` cosets (`135,142 > 135,093`)** wins standalone at $d=10$ with $b_{10}=0$!

### 2.2 Top-Down Skeleton — Vertical Chain 2 (`LB`)

- **Target Theorem:** $\Theta(C_7) > 3.258840066218353$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean)) via an explicit zero-edge witness at $d=10$ ($\ge 135{,}093$, or $a_{10} \ge 134{,}800$ with $q \ge 4$ `SepFamily` ports clearing $135{,}092.54^2$ at $d=20$), $d=8$ ($\ge 12{,}721$), or $d=7$ ($\ge 3{,}904$).
- **Main Construction (M):** Co-packed `G310` ($d=10$) or `G28` ($d=8$) multi-coset core combining `w_3` hyperplane reduction (`5.413%` deg on `[1,0,0,0,0,5,4,0,0,0]`) with **coset-specific `0`-hit `bin01` pair shifts (`P05`/`P18`, `9%–15%` conflict rate)** and/or **`H-C1` vertex-cover pruning**, meeting `1D+2D <= 0.02%`, `effMult < 4.0`, `maxF/M <= 0.72`.
- **Sub-Theorem A (Verified — Exact Redundant-Coord Spectral Control):** `G310` (`45/45` free pairs) admits `0/9`-hit $\alpha^{(i)}$ on all `10/10` coords (`[0,1,0]` universal on `{0,3,4,5,8}`); alternating `P05` and `P18` hits all `84` `w_3` modes (`1D+2D = 0.0000%` identically), while $S_7$-orthomorphism $\pi=(0,3,6,1,5,4,2)$ preserves `1D+2D = 0.0000%` on both `G28` and `G310`.
- **Sub-Theorem B (Verified — Toy LNS & Matching Obstructions):** Never apply post-hoc shifts (`36,568` edges) or random greedy (`129` vs `394` cosets = `27%` of $\vartheta(Q_{G310}) = 471.01$); `H-C1` requires `min_vertex_cover < 343` (`bin01_0` drops `343 -> 196` on ~`45%` of `1`-to-`1` pairs); and `d=6, 7` CP-SAT proves uncondensed rigid `L7u` (`3,430`, `maxF/M=0.672`) beats naive shifted variants inside frozen LNS (`0` shifted cosets chosen).
- **Sub-Theorem C (`sorry` — Single Load-Bearing Open Lemma & Kill-Switch):** Does full-quotient bit-sliced `XOR+POPCOUNT` (`14.15 TOPS`) + CP-SAT co-packing on `C_7^{10} / G310` (starting from rigid `G310` LNS inside `w_3` `[1,0,0,0,0,5,4,0,0,0]` and selectively toggling `P05`/`P18` `bin01` ONLY on hyperplane-condensing cosets or `1`-slice collisions) reach **$\ge 394$ cosets (`> 135,092`, or $\ge 134{,}800$ + $b_{10} \ge 8{,}885$ `SepFamily`)** at `maxF/M <= 0.72, effMult < 4.0`?
- **Pre-Registered Stage 3 Kill-Switch:** First benchmark **rigid** `G310` LNS (`823,543` cosets, `7.045%` deg) on CPU/GPU (`5 min`): if unconstrained rigid `G310` stalls below `394` cosets (or `393` with `q>=4` ports) even *without* anti-condensation, **prune `G310` immediately** (`Wall 25` generalization) and route all Stage 3 `LB` compute to Stage 11's verified Tier-1 CPU `S1-A1`/`S1-A2` `Sep10+` (`3.258897` ceiling on `H_705`).
