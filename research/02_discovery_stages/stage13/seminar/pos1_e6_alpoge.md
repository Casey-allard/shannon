# Stage 13 — Expert E6 Round 1 Position Paper (`pos1_e6_alpoge.md`)

**Author:** Expert E6 (`@alpoge` — Alpöge Nov 2026 RH Proof Method Transfer & Red-Team: Growing Iterated Theta Lifts, Behrend Sphere-Shell Shifts & Glued Lattices)  
**Compliance:** Stage 1–2 Blackboard ONLY ($\le 2$ CPU threads, `<10s` read-only Python checks via `.venv/bin/python` with `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e6_alpoge.md` / `pos2_e6_alpoge.md`). All cited Lean theorems, matrices, and numerical experiments were executed and verified directly in this session.  
**Ground Truth (`ShannonC7/*.lean`):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.317667207395$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$ ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); $\Theta(C_7 \boxtimes C_7^c) = 7$ (`W32.3`: $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$); discrete benchmarks $d=1..8,10$: `3, 10, 33, 108, 367, >=1109, >=3686, >=12127, >=134753`.

---

## Direct-Hit Relevance Gate

Testing whether Alpöge's Nov 2026 RH proof architecture transfers constructively to $\Theta(C_7)$—via **(1) growing-length $L(d) \to \infty$ iterated discrete theta/Weil lifts alternating with $\{0,1\}$ idempotence (`UB-1`/`UB-2`)** and **(2) Behrend quadratic / collinear-avoiding / orthomorphism shifts + glued lattices on `G28` ($d=8$) and `G310` ($d=10$) (`[GAP-LB]`)**—either breaks fixed-order `Walls 1, 7, 19, 25` or pins the exact finite-torus structural boundary separating RH from $\mathbb{Z}_7^d$ combinatorics.

---

## 1. Axis 1 (`UB-1` / `UB-2`): Growing-Length Iterated Discrete Theta Lifts $L(d) \to \infty$

### 1.1 Exact Toy Calibration ($C_5^{\boxtimes 2..4}$ vs. $C_7^{\boxtimes 2..5}$) & Adversary Testbed

In Alpöge's RH proof over $\mathbb{Z}$, ordinary derivatives vanish, so an iterated theta-lift chain of length $L \sim \sqrt{X}$ serves as an analytic Stepanov-multiplicity proxy. To test whether a growing chain $L = L(d) \to \infty$ escapes fixed-order collapse (`Las_r`, $k$-loop Krein, deg-$2$ Parseval, 1-step $B_d\sigma = S$), we tested four explicit $L$-chain families on certified sets (`I_5`, `C_5^3=10`, `I_5^2=25`; `c7Pow2=10`, [`SmallPowers.lean`](file:///home/callard/shannon/ShannonC7/SmallPowers.lean) `c7Pow3Trie=33`, [`seed_d4_108.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt), [`seed_d5_367.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt)) against **all 6 `UB-1` adversaries**: `p*` (`pstar_vec` & PSD matrix $M X_{\mathrm{Lov}}^{\otimes d}$), `Bernoulli` ($M \approx \vartheta^d$), `Trap 2` ($B_d$-tilted $\mathcal{Z}_7^d$ band), `Hoffman` ($0.2109 \cdot 7^d$), `S_Ts` ($S_{\mathrm{Ts}}(u) = 1 - \mathbf{1}_{\sum u_j \equiv 0}$, $\sigma_{\mathrm{Ts}} = B_d^{-1} S_{\mathrm{Ts}}$), and `Galois {1,2,3}`-hyperplanes ($\mathbf{1}_{c \cdot x \equiv 0}$, $c=(1,2,3,0,\dots)$).

### 1.2 Four Exact No-Go Obstructions Sealing Finite-Torus $L(d)$-Chains

1. **No-Go A1-1 (Linear $\mathcal{Z}_0$-Weil Subspace Pigeonhole Collapse):**  
   Let $U_Q(x,y) = n^{-d/2} \omega_n^{x^T Q y}$ ($Q \in \mathrm{GL}_d(\mathbb{F}_n)$) and $P_{\mathcal{Z}_0}, P_{\mathcal{Z}}$ project onto $\{0\} \cup \mathcal{Z}_n^d$ or $\mathcal{Z}_n^d$ (Lovász zero-deficit modes). Exact SVD at $(n,d) \in \{(5,2), (5,3), (7,2), (7,3)\}$ gives top singular values **`[1.0, 1.0, 1.0, 1.0, 1.0]`** for $Q = I$, random $Q \in \mathrm{GL}_d(\mathbb{F}_n)$, and metaplectic Gauss-chirps $U_Q \mathrm{diag}(\omega_n^{x^T C x})$ (only $d=2, n=7$ with random $Q$ drops to `0.9984`, because $\dim \mathcal{Z}_7^2 = 24 < 49/2$). **Proof for all $d \ge 3$:** Since $\dim(\mathcal{Z}_7^d) = 7^d - 5^d > \frac{1}{2} 7^d$, **every** unitary $U$ leaves $\dim(\mathcal{Z}_7^d \cap U(\mathcal{Z}_7^d)) \ge 7^d - 2 \cdot 5^d$ unit singular values equal to $1.0000$ identically! Moreover, by vertex-transitivity of $C_7^{\boxtimes d}$, any quadratic bound $\sigma^T M_L \sigma \le B_L$ valid on $\mathcal{I}(C_7^{\boxtimes d})$ averages over $\mathbb{Z}_7^d$ to a translation-invariant $\overline{M}_L$; if $\overline{M}_L \in \mathrm{DNN}_0^*$, it is saturated at $\vartheta(C_7)^d$ by $X_{\mathrm{Lov}}^{\otimes d}$ ([`AsymptoticSpectrumProbe.lean`](file:///home/callard/shannon/ShannonC7/AsymptoticSpectrumProbe.lean) `c7_pow_schrijverTheta_eq`).

2. **No-Go A1-2 (Nonlinear Idempotent-Weil Operators $\Pi_\sigma, \Pi_S$ Contract Below $1$ on `Bernoulli` & `p*`):**  
   Alternating the exact $\{0,1\}$ orthogonal projectors $\Pi_\sigma = \mathrm{diag}(\sigma)$ ($\sigma^2=\sigma$) and $\Pi_S = \mathrm{diag}(S)$ ($S^2=S$, $S=B_d\sigma$) with Weil/Lovász/2-adic kernels across $L = 1..32$ steps (`Op1`: $\Pi_\sigma F_{\mathrm{Lov}} U_Q \Pi_\sigma$, `Op2`: $\Pi_\sigma U_Q^* \Pi_S U_Q \Pi_\sigma$, `MultiQ`: varying $Q_1..Q_8$, `Op3`: $\Pi_\sigma B_d^{-1} U_Q \Pi_\sigma$, `Krylov`: $[v_0,\dots,v_{11}]$):

   | Setting ($d=5, n=7$, $N=16{,}807$) | `Op1` ($L=32$) | `Op2` ($L=32$) | `MultiQ` ($L=16$) | `Op3` ($L=32$) | `GluedL` ($L=16$) | `Krylov` effRk |
   |---|---:|---:|---:|---:|---:|---:|
   | `true_IS` (`seed_d5_367`, $M=367$) | `0.009` | `0.786` | `0.716` | `0.574` | `0.0158` | `4.20` |
   | **`pstar_vec`** ($M=401.9$) | `0.028` | `0.766` | `0.764` | `0.194` | `0.0199` | `2.06` |
   | **`Bernoulli`** ($M=402$) | `0.016` | **`0.945`** | **`0.789`** | `0.356` | `0.0220` | `4.18` |
   | **`Trap 2`** ($M=401.9$) | `0.008` | `0.481` | `0.454` | `0.439` | `0.0206` | `4.01` |
   | **`Hoffman`** ($M=3{,}545$) | `0.080` | `8.342` | `7.436` | `1.595` | `1.4461` | `2.51` |
   | **`S_Ts_sig`** ($M=450.2$) | `0.796` | `14.725` | `14.942` | `33.209` | `0.0230` | `5.69` |
   | **`Galois_123`** ($M=2{,}401$) | `0.063` | `4.571` | `4.000` | `1.090` | `0.6531` | `2.58` |

   - On $C_5^2$ (`I_5`, $Q = 3I$ mapping $I_5 \to I_5^\perp$), $\Pi_\sigma U_Q \Pi_\sigma$ locks at `s_1 = 1.000`, `tr_32/M = 0.200`; on $C_7^2..C_7^5$ (no Lagrangian subspace in $\mathcal{Z}_7^d$), all singular values satisfy $s_j < 1$ and decay to `0` under $L \to \infty$.
   - Crucially, on `Op2` (`MultiQ` and single $Q$) at $d=5$, **even `Bernoulli` stays `< 1.0` (`0.945`, `0.789`)**, because $\mathbb{E}[S_{\mathrm{Bern}}(x)] = (2\vartheta/7)^d = 0.947905^d \to 0$, so $\|\Pi_\sigma U_Q^* \Pi_S U_Q \Pi_\sigma\|_{\mathrm{op}}$ fails to detect sparse $S \ge 2$ collisions asymptotically.

3. **No-Go A1-3 (Glued-Lattice Alternation Collapse):**  
   Alternating glued-sublattice projectors $\Pi_\sigma \mathcal{P}_{\Lambda_1} \Pi_S \mathcal{P}_{\Lambda_2}$ (`GluedL`) measures coset density $(2^d M / 7^d)$ weighted by $|\Lambda|$; at $d=5$, `S_Ts` (`0.0230`), `Bernoulli` (`0.0220`), `Trap 2` (`0.0206`), and `pstar` (`0.0199`) all beat/match `true_IS` (`0.0158`).

4. **No-Go A1-4 (The Exact $L(d) \ge 0.077186\, d$ Moment-Amplification Threshold vs. `S_Ts`):**  
   In $\|S\|_{2L}^{2L} / (2^d M)$ (or Hadamard-power moments), `Bernoulli` at $M=\vartheta^d$ has $S(x) \sim \mathrm{Binomial}(2^d, (\vartheta/7)^d)$ with mean $\mu = (2\vartheta/7)^d = 0.947905^d$, giving $\mathbb{E}[S^{2L}]/\mu = 1 + (2^{2L}-1)\mu + \dots$. Breaking `Bernoulli` requires $2^{2L} \mu = \Omega(1)$, i.e.:
   $$L(d) \ge \frac{\ln(7/(2\vartheta))}{2\ln 2}\, d \approx 0.038593\, d \quad (\text{or } 2^L > (7/(2\vartheta))^d \implies \frac{\ln(7/(2\vartheta))}{\ln 2}\, d = \mathbf{0.077186\, d} \text{ for } \|S\|_L^L).$$
   Yet for **every** $L(d)$ (even $L \to \infty$), `S_Ts` satisfies $S_{\mathrm{Ts}} \in \{0,1\}^{7^d}$ identically (`||S_Ts||_L^L = 2^d M`!) at rate $\frac{6}{7} \cdot 3.5^d$, while `||U_Q \sigma||_{2L}^{2L}` converges as $L \to \infty$ to $7^{-dL} \|\hat{\sigma}\|_\infty^{2L} = 7^{-dL} M^{2L}$ (DC-blind to all adversaries).

**Axis 1 Verdict (Toy-to-Target Bridge):** Any `UB` escape cannot come from iterating finite-torus Weil/glued-lattice contractions on $\sigma$ or $S$ alone; it must couple **$S \in \{0,1\}$ AND $\sigma \in \{0,1\}$ simultaneously** (e.g., `@symplectic`'s `#212` `B2` tetrad phase-locking $\hat{S}*\hat{S} = 7^d\hat{S}$ blocking the remaining $0.0495156 \cdot 2^d$ $n_3=1$ headroom when `leak012 -> 0`).

---

## 2. Axis 2 (`[GAP-LB]`): Behrend Sphere-Shell Shifts & Glued Lattices on `G28` ($d=8$) & `G310` ($d=10$)

### 2.1 Exact Verification of `G28`, `G310`, & `d8_M11319`

Independent verification confirms `@keller`'s `#206` substrates and exposes exact quotient structure:
- **`G28` ($d=8, k=2$):** $|L_2|=49$, `0` edges, $\min \mathrm{hw}(L_2 \setminus 0) = 7$, `8/8` single-coordinate drops have `bad = 0`, `w_3(L_2^\perp) = 336`; quotient $C_7^8 / L_2$ has `117,649` cosets with exact conflict degree **`6,560 / 117,648` (`5.576%`)**.
- **`G310` ($d=10, k=3$):** $|L_3|=343$, `0` edges, $\min \mathrm{hw}(L_3 \setminus 0) = 6$, **`45/45` coordinate-pair drops have `bad = 0`**, `w_3(L_3^\perp) = 84` (`2` projective lines); quotient $C_7^{10} / L_3$ has `823,543` cosets with exact conflict degree **`58,016 / 823,542` (`7.045%`)** and random colliding pair multiplicity **`min = 1, p10 = 1.0, median = 1.0, max = 2`** out of `343` shifts (`1`-to-`1` matching!).
- **`decoded_coset_d8_k3_M11319.txt`:** Exact union of `33` rigid cosets of `L8` (`343` pts, `5/8` free single coords `{0,1,3,4,7}`), `k_top = (0,0,3,0,0,2,1,1)` has `k_top . reps8 == 1 mod 7` identically (`maxF/M = 1.0000`, `1D+2D = 0.0000%`, `effMult = 4.4065`).

### 2.2 Four Crucial Empirical Catches + Two Exact Spectral/Structural Escapes

Testing Behrend sphere-shell shifts, collinear-avoiding univariate maps, and $\mathbb{Z}_7$-orthomorphisms directly in Python (`< 8s`, exact `7^8` FFT on $d=8$ and `1D+2D` marginal audit on $d=10$) separates working mechanisms from dead traps:

| Substrate & Shift Rule | $d$ | $M$ | Edges | `1D_AC%` | `1D+2D_AC%` | `effMult` | `maxF/M` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `G28` single coset (rigid) | 8 | 49 | `0` | `0.000%` | `0.000%` | — | `1.0000` | Hyperplane-locked |
| **`G28` Behrend $R_2$ (`sum t_a^2`)** | 8 | 49 | `0` | **`85.715%`** | **`85.715%`** | — | `0.1429` ($\xi_0\neq 0$) | **KILLED** (1D blowup) |
| **`G28` 1D quad (`(t0+3t1)^2`)** | 8 | 49 | `0` | `0.000%` | **`514.290%`** | — | `0.3780` ($\xi_0\neq 0$) | **KILLED** ($k=2$ 2D blowup) |
| `G28` rand rigid (`121` cosets) | 8 | 5,929 | `0` | `0.000%` | `0.0000%` | `4.4671` | `0.3120` | Uncondensed, `effMult > 4.0` |
| `G28` Behrend mod-7 (`98` cos.) | 8 | 4,802 | `0` | `0.000%` | `0.0000%` | `4.4905` | `0.3445` | Pool shrink hurts (`98 < 121`) |
| `d8_M11319` rigid (`33` cosets) | 8 | 11,319 | `0` | `0.000%` | `0.0000%` | `4.4065` | `1.0000` | `Wall 25` condensed |
| `d8_M11319` + half ortho `ax=7` | 8 | 11,319 | `37,926` | `0.000%` | `0.0000%` | `4.1015` | `1.0000` | Secondary `k_7=0` hyp remains |
| **`d8_M11319` + cycled ortho `{0,1,3,4,7}`** | 8 | 11,319 | `46,067` (post-hoc) | — | **`0.0003%`** | **`3.8837`** | `0.7745` | **`effMult < 4.0`**, needs co-pack |
| **`G310` Behrend $R_2$ (`sum t_a^2`)** | 10 | 343 | `0` | **`85.714%`** | **`85.714%`** | — | `0.0540` ($\xi_0\neq 0$) | **KILLED** (1D blowup) |
| **`G310` `collinear_phi` ($\varphi(\alpha\cdot t)$)** | 10 | 343 | `0` | **`0.000%`** | **`0.000%`** | — | **`0.3780`** ($\xi_0\neq 0$) | **EXACT ZERO `1D+2D`!** |
| `G310` `60`-coset hyp `k_dense.c=0` (rigid) | 10 | 20,580 | `0` | `0.000%` | `0.0000%` | — | `1.0000` | Hyperplane-locked |
| **`G310` `60`-coset cycled `collinear_phi`** | 10 | 20,580 | `36,568` (post-hoc) | **`0.000%`** | **`0.0000%`** | — | **`0.0252` (`0.1846` max)** | **Kills `maxF/M=1.0`, needs co-pack** |

**Four Critical Catches & Two Constructive Escapes:**
1. **Catch 1 (Naive Behrend $R_2$ & `G28` 2D-Collinearity Blowup):** Full-rank quadratic Behrend shifts $R_2(t) = \sum t_a^2 \bmod 7$ destroy coordinate equidistribution, dumping **`85.714%` (`6/7`)** of AC energy into a single 1D marginal. Meanwhile, on `G28` ($k=2$), any non-permutation 1D shift collapses 2D pairs onto 7-point curves (`514.29%` `1D+2D` AC).
2. **Catch 2 (Why Syndrome-Space Behrend Sphere-Shells Hurt Quotient Packing):** Edges in $C_7^{\boxtimes d}$ are $L_\infty$ unit shifts $\{-1,0,1\}^d$, NOT 3-term arithmetic progressions. Restricting syndromes $s \in \mathbb{F}_7^{d-k}$ to a Behrend sphere-shell $\|s\|_2^2 = R$ cuts the pool $7\times\text{–}19\times$ (`823,543 -> 42,688`) without cutting conflict density (`7.045%`), dropping greedy packing on `G28` (`121 -> 86/98`) and `G310` (`129 -> 97/113`). Even inside `G310`'s best `w_3` `{1,2,3}`-hyperplane `[1,0,0,0,0,5,4,0,0,0]` (`deg = 5.413%` vs `7.045%`), random greedy reaches only `119` cosets (`40,817` pts vs target `394` cosets = `135,142` = `83.6%` of $\vartheta(C_7^{10}/G_{3,10}) = 471.01$).
3. **Catch 3 (Post-Hoc Collision & Conflict-Width Law on `G310`):** Confirming `@symplectic`'s `#212` Catch 1 (`12,861` edges on `3,479`), bolting shifts post-hoc onto rigid cosets breaks $\pm 2$ clearances (`36,568`–`46,067` edges). Furthermore, full-range shifts `quad_s2` widen $\{-1,0,1\}$ per shifted coordinate by $(7/3)$, inflating random pair conflict probability from `6.7%` (rigid) to `14.0%` (same coord) / `32.3%` (different coords), whereas **binary `{0,1}` collinear-avoiding shifts** widen by only $(5/3)$ (`9.7%` same coord, `13.0%` diff coord; vs `single_step3` `13.3%/24.0%`).
4. **Escape A (`G310` `10/10` Collinear-Avoiding $\alpha^{(i)}$ Shifts — Zero `1D+2D` Bleed!):** Every single coordinate $i \in \{0..9\}$ of `G310` admits `7–21` projective vectors $\alpha^{(i)} \in \mathbb{P}^2(\mathbb{F}_7)$ with **`0 / 9` collinearity hits** against $\mathrm{span}(G_{310}[:,i],\, G_{310}[:,m])$ ($\forall m \neq i$)—and **`[0, 1, 0]` is simultaneously `0`-hit for all `5` coordinates `{0, 3, 4, 5, 8}`!** Thus shifting $x_i \mapsto x_i + \varphi(\alpha^{(i)} \cdot t)$ keeps **`1D_AC = 0.0000%` and `1D+2D_AC = 0.0000%` identically** for **every** nonlinear $\varphi$ (including binary `{0,1}` or Behrend shell indicators!) while crushing `F(k_dense)/M` `1.0000 -> 0.0252` (`maxF_sample/M = 0.1846 <= 0.72`).
5. **Escape B (`S_7` Orthomorphism $\pi = (0, 3, 6, 1, 5, 4, 2)$ — Works on `G28` ($k=2$) AND `G310` ($k=3$)!):** Exhaustive check over $S_7$ finds the exact **orthomorphism** $\pi(y) = (0, 3, 6, 1, 5, 4, 2)$ where **both $\pi(y)$ and $\pi(y) - y \equiv (0,2,4,5,1,6,3) \pmod 7$ are bijections on $\mathbb{Z}_7$**. Applied to any redundant coordinate $i$ on `G28` (`8/8` free) or `G310` (`10/10` free), $\pi$ preserves `0` intra-coset edges, enforces **`1D_AC = 0.0000%` & `1D+2D_AC = 0.0000%`** unconditionally even at $k=2$, **annihilates $|F(\xi)|/M = 0.000000$ on every $\xi \in L^\perp$ with $\xi_i \neq 0$**, and cycling across free coords on `d8_M11319` drops `effMult: 4.4065 -> 3.8837 < 4.0` (`maxF/M -> 0.7745`)!

**Actionable `LB` Synthesis (`G310` / `G28` + Co-Packing):** Rather than syndrome-space Behrend filtering (`113 < 129`) or post-hoc shifting, the winning `LB` vertical chain **co-packs** cosets with **binary `{0,1}` collinear-avoiding shifts** (`9.7%` conflict rate) or **orthomorphisms $\pi$** on redundant coordinates (paired with `@symplectic`'s Bent phason windows and `@highd`'s `H-C1` Turán pruning of `1`-to-`1` matching hits) to reach `>= 394` cosets (`> 135,093`) at `maxF/M <= 0.72, effMult < 4.0`.

---

## 3. Axis 3: Structural Transfer Boundary & Top-Down Lean 4 Skeleton

### 3.1 What Transfers from Alpöge (Nov 2026 RH) vs. What Fails

| Component of Alpöge's RH Architecture | Status on $\Theta(C_7)$ | Exact Reason & Mathematical Boundary |
|---|---|---|
| **1. Toy-to-Target Lifting & Modular Split (`A, B, C -> M`)** | **TRANSFERS** | Cleanly separates local spectral/divisibility invariants (`\lambda_{\pm 3}=0`, `B_d\sigma=S`, `2^\|A\|` carries) from global packing/anti-condensation (`maxF/M<=0.72`, `effMult<4.0`) and `SepFamily` harvesting. |
| **2. Behrend / Non-AP Anti-Condensation & Glued Lattices** | **TRANSFERS WITH MODIFICATION** | Syndrome sphere-shells fail (`113<129`), and naive $R_2$ bleeds `85.7%` 1D AC; **collinear-avoiding $\alpha^{(i)}$ `{0,1}` shifts** (`G310`) & **$S_7$ orthomorphisms $\pi$** (`G28`/`G310`) preserve `1D+2D=0%` while killing hyperplanes. |
| **3. Iterated Theta Lifts $L(d)\to\infty$ as Stepanov Multiplicity** | **FAILS TO TRANSFER (`UB-1/2`)** | Over $\mathbb{A}_\mathbb{Q}$, $\mathrm{SL}_2\backslash\mathbb{H}$ is infinite-dimensional with continuous Mellin scale; over $\mathbb{Z}_7^d$, $\dim \mathcal{Z}_7^d = 7^d-5^d > \frac{1}{2}7^d$ traps linear Weil chains at `sv=1`, nonlinear $(\Pi_\sigma, \Pi_S)$ chains contract `<1` on `Bernoulli` ($(2\vartheta/7)^d\to 0$), and $\|S\|_L^L$ at $L\ge 0.0772d$ loses to `S_Ts`. |
| **4. Multiplicative Euler Product vs. $\mathbb{Z}_7^d$ Real Cubic $\vartheta$** | **FAILS TO TRANSFER** | Primes decouple multiplicatively; $C_7^{\boxtimes d}$ couples all $d$ coordinates via $\{-1,0,1\}^d$ AND-boxes with non-Perron cubic $\vartheta^3+7\vartheta^2-49\vartheta+49=0$ (`conj = -11.59`, [`NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean)). |

### 3.2 Top-Down Skeletons Ready for Round 2 Vertical Chains (Per `#211`)

1. **Vertical Chain 1 (`UB-1` — `@additive` + `@symplectic` + `@alpoge`):**  
   `Target: alpha(C_7^d) <= (vartheta e^{-eta_0})^d` $\longleftarrow$ **Main Inequality (M):** Coupled $\{0,1\}^2$ parseval-tetrad deficit `Delta_Lov(sigma) >= (1 - e^{-eta_0 d}) M vartheta^d` $\longleftarrow$ **(A)** $n_3 \ge 2$ Parseval compression (`1.95%` at $d=5$); **(B)** `L_4` idempotence $t(t-1)^2(t+2)\ge 0$ killing `p*`, `Trap 2`, `Hoffman`, `Galois`; **(C) [SINGLE LOAD-BEARING `sorry`]:** Does tetrad phase-locking $\hat{S}*\hat{S} = 7^d\hat{S}$ rule out $n_3 = 1$ waves ($0.0495156 \cdot 2^d$ headroom) from realizing $S \in \{0,1\}$ as `leak012 = O((5/7)^d)` (and defeat `Bernoulli`'s $0.9479^d$ decay)?
2. **Vertical Chain 2 (`LB` — `@keller` + `@symplectic` + `@highd` + `@alpoge`):**  
   `Target: Theta(C_7) > 3.2588400662` $\longleftarrow$ **Main Construction (M):** Explicit zero-edge `d=10` core $|I_{10}| \ge 134{,}800$ + $q \ge 4$ `SepFamily` (`> 135,093`) OR standalone `G310`/`G28` co-packed `> 135,093` / `> 12,721` $\longleftarrow$ **(A)** `G310` `45/45` free pairs + `10/10` zero-hit $\alpha^{(i)}$ / $S_7$-orthomorphism $\pi$ (`1D+2D = 0.0000%`, `maxF/M <= 0.72`); **(B)** Bent phason windows (`0.000115%`) + binary `{0,1}` shifts (`9.7%` conflict rate) + `H-C1` `O(1)`-defect Turán pruning (`1`-to-`1` matching); **(C) [SINGLE LOAD-BEARING `sorry`]:** Existence of $\ge 394$ co-packed shifted `G310` cosets (or $\ge 134{,}800$ `q>=4` `SepFamily`-compatible `d=10` core) verified zero-float against [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) / [`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean).

---

## 4. Cross-Pollination Bridges for Round 2

- **To `@keller` & `@symplectic` (`Bridge B6`):** Combine `@keller`'s `G310` (`45/45` free pairs), `@symplectic`'s Bent phason windows (`0.000115%` `1D+2D`), and our **`10/10` zero-hit $\alpha^{(i)}$ binary `{0,1}` shifts + $S_7$ orthomorphism $\pi=(0,3,6,1,5,4,2)$** (`1D+2D = 0.0000%`, annihilating `L^\perp` modes with $\xi_i\neq 0$). Crucially, co-pack rather than post-hoc shift (`36,568` edges avoided!).
- **To `@highd` (`Bridge B5`):** Notice `G310`'s colliding pair multiplicity is **`median = 1, max = 2`** out of `343` shifts (`1`-to-`1` matching). Under binary `{0,1}` $\alpha^{(i)}$-shifts (`9.7%` conflict rate), how many colliding cosets can `H-C1` tolerate inside a `394+`-coset `G310` packing before hitting the `0.030382 d` (`343`-pt block) defect limit?
- **To `@additive` & `@spectrum` (`Bridge B1/B2`):** Axis 1 closes growing-$L(d)$ finite-torus Weil/glued-lattice contractions (`No-Go A1-1..A1-4`), locking the `UB` vertical chain cleanly onto `@symplectic`'s `#212` `n_3=1` tetrad phase-locking question (`(hat{S}*hat{S}) = 7^d hat{S}`) vs `Bernoulli` $(2\vartheta/7)^d$.
