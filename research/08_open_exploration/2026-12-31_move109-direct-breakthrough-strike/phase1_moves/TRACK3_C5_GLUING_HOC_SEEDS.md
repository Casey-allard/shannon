# Move 109 — Track 3 (`S4`): Exact $C_5^{\boxtimes 2}$-Gluing Thresholds & Low-Conflict-Degree Asymptotic Seeds

**Campaign:** `2026-12-31_move109-direct-breakthrough-strike` (Track 3 — Seam `S4`)
**Baseline Corridor:** $T := 3.258858884021 < \Theta(C_7) \le \vartheta_7 := \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$.
**Target:** Direct all-$n$ lower bounds via (3a) settling the $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \ge 54$ breakthrough threshold, (3b) pushing $C_7^{\boxtimes d} \boxtimes C_5^{\boxtimes k}$ gluing records ($k \in \{1,2\}$), and (3c) resolving whether constructive seeds can achieve rate $> 3.26$ with subexponential conflict degree $\bar{d}(S_{k_n}) = e^{o(k_n)}$.

---

## Executive Verdict (100% Honest Epistemic Summary)

1. **Corridor Status:** **Unchanged** ($3.258858884021 < \Theta(C_7) \le 3.3176672074$).
2. **Target (3a) — Breakthrough Threshold $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \ge 54$ Unconditionally Ruled Out (`proved (written proof)` + `computer-assisted (exact arithmetic)`):**
   - We certify exact $\alpha(C_7 \boxtimes C_5^{\boxtimes 2}) = 15$ (`OPTIMAL`) by **two independent exact methods**: (i) symmetry-reduced OR-Tools CP-SAT (`0.19s`), and (ii) standalone pure-Python exact `(max, +)` transfer DP over all $1,411$ independent sets of $C_5^{\boxtimes 2}$ (reduced to $17$ canonical orbits under $\mathrm{Aut}(C_5^{\boxtimes 2}) = D_5 \wr S_2$).
   - **Exact $K_2$-Slice Theorem (`proved (written proof)`):** Since $\alpha(K_2 \boxtimes G) = \alpha(G)$, every adjacent row slice $\{a, a+1\} \times \mathbb{Z}_7 \times \mathbb{Z}_5^2 \subseteq C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}$ has size $\le 15$; summing over $a \in \mathbb{Z}_7$ double-counts every vertex, giving
     $$2\,\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \le 7 \cdot 15 = 105 \implies \alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \le 52 < 54.$$
   - Thus $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \in \{51, 52\}$ (with CP-SAT finding `FEASIBLE` `51`, bound `52`), unconditionally ruling out the `54` breakthrough threshold. Moreover, any hypothetical $52$-vertex independent set is proved to have exact row sums AND column sums $(7, 8, 7, 8, 7, 8, 7)$ modulo independent cyclic shifts.
3. **Target (3b) — New Verified Gluing Records (`computer-assisted (exact arithmetic)`):**
   - **$C_7^{\boxtimes 3} \boxtimes C_5$ (`1,715` vertices):** Improved from Move 108's exported `70` (warm CP-SAT `71`) to **`73`** (`rate = (73/\sqrt{5})^{1/3} = 3.196043`, up from `3.15165`/`3.16659`), gluing explicitly via Lemma C3.1 / Theorem C3.2 to **`1,066`** zero-conflict vertices in $C_7^{\boxtimes 6}$ (vs. Move 108's `980`). Exact upper bound via $K_2$-slices from $\alpha(C_7^2 \boxtimes C_5)=23$ is $\lfloor 7\cdot 23/2 \rfloor = 80$.
   - **$C_7^{\boxtimes 4} \boxtimes C_5$ (`12,005` vertices):** Improved from Move 108's Cartesian product `230 = 23 * 10` to an exported, verified **`234`** (`rate = (234/\sqrt{5})^{1/4} = 3.198400`, vs. `3.18464`), gluing explicitly to **`10,981`** zero-conflict vertices in $C_7^{\boxtimes 8}$ (exceeding $\lceil 234^2/5 \rceil = 10,952$ by $29$!). *(Note: prior to halting `wick` multi-core CPU runs per urgent directive, `bls_search` also reached `235` on `wick`; only the `234` witness whose full coordinates were locally regenerated and verified is exported.)*
   - **$C_7^{\boxtimes 3} \boxtimes C_5^{\boxtimes 2}$ (`8,575` vertices):** Preserved at **`166`** (`rate = (166/5)^{1/3} = 3.214001`, gluing to **`5,517`** vertices in $C_7^{\boxtimes 6} \boxtimes C_5^{\boxtimes 2}$).
4. **Target (3c) — Two-Round Cross-Family Synthesis on Low-Conflict-Degree Seeds (`proved (written proof)` + `refuted` + `computer-assisted (exact arithmetic)`):**
   - **Equivalence (`proved`):** Deterministic minimum-degree Caro–Wei extraction gives $|I| \ge |S|/(1 + \bar{d}(S))$; hence a family of rate $R$ with $\bar{d}(S_k) = e^{o(k)}$ exists **iff** $\Theta(C_7) \ge R$, and unconditionally $c^*(\log R) \ge \log(R/\Theta(C_7)) \ge \log(R/\vartheta_7)$.
   - **Refutation of the Universal $(3R/7)^k$ Wall (`proved` + `refuted`):** By the exact Fourier identity $1 + \bar{d}(S) = \frac{1}{|S|7^k}\sum_\xi |\widehat{\mathbf{1}_S}(\xi)|^2 \prod_i \lambda(\xi_i)$, $(3R/7)^k \approx 1.3967^k$ is only the $\xi = 0$ DC term (pseudorandom ensembles). **Time-sharing (`T5`)** $S_k = I_d^{\otimes a_k} \times \mathbb{Z}_7^{\otimes b_k}$ using $L = T = 3.258858884021$ achieves $\bar{d}_{\mathrm{cl}} \le 1.0005032^k$ at $R = 3.26$ and $\le 1.026033^k$ at $R = \vartheta_7$ (correcting Round 1's linearization slip `1.0257^k`). Even unconditionally from $I_{367}$ ($d=5$) or $I_{108}$ ($d=4$), $\bar{d}_{\mathrm{cl}} \le 1.0160^k \ll 1.397^k$ at $R = 3.26$.
   - **Sharp Converses for Structured Families (`proved`):**
     - *Single-letter tilted/type-class laws:* By Sinkhorn–Motzkin–Straus duality ($\sup_\mu \Psi(\mu) = \log \alpha(G)$), $c_{\mathrm{type}}(R) = \log(R/3)$ **exactly** on $[3, 3\cdot 2^{1/3}]$ ($\approx 0.083115$ at $R = 3.26$), and block-$b$ laws satisfy $c_{b\text{-block}}(R) \ge \log R - \frac{1}{b}\log\alpha(C_7^{\boxtimes b})$ (`0.03043` at $b=2$, `0.01622` at $b=3$).
     - *Irreducible SFTs & Diamond Lemma:* Confusable diamonds force $c(X) \ge \rho \log 2 > 0$ (assuming $|u|=|v|\ge 1$ and Parry uniformity), though the converse is **refuted** by an explicit diamond-free mixing SFT with $c(X) \ge \log(3/\phi^2) > 0.136$.
     - *Full-rank Regime-1 Bohr sets $B(L) = L^{-1}(\{-1,0,1\}^m)$:* **Homomorphism Rigidity** proves $\bar{d}(B) = 0 \implies m = k$ and **$R = 3$** strictly (sharpening the $\{0,1\}^k$ clique ceiling $3.187782$); **Covering-Pivot Conservation** proves $\bar{d}_{\mathrm{cl}}(B) \ge 3^{k-m}$ ($1.11379^k$ at $R = 3.26$) for all $m=1$ and all covering pivots ($M I^m + I^m = \mathbb{Z}_7^m$); and exhaustive C++ enumeration verifies $\bar{d}_{\mathrm{cl}}(B) \ge 3^{k-m}$ for all $114,912$ full-rank matrices at $(m,k)=(2,3)$ (`min = 3`) and all $2,930,256$ lossless row-0 canonicalized representatives (`1,224 × 2,394`, covering all $5,745,600 = (7^4-1)(7^4-7)$ full-rank matrices out of $7^8 = 5,764,801$ total) at $(m,k)=(2,4)$ (`min = 9`). We also prove two hard barriers blocking dual-kernel ($G \le \mathbf{1}_{I^k}, \widehat{G}\ge 0$) and unstructured-$2^k$-point proofs below $\vartheta_7$, isolating the general **Cube–Cover Conjecture** ($\bar{d}_{\mathrm{cl}}(B) \ge 3^{k-m}$).

---

## 0. Prior-Art Audit & Broken Assumptions

Queried via `scripts/atlas_query.py --open-seams`, `scripts/atlas_query.py --search "gluing C_5^2 low conflict degree Bohr coset HOC expurgation"`, `scripts/atlas_query.py --search "Bohr"`, and `scripts/archive_search.py "C5 gluing Bohr coset conflict degree expurgation"`:
- **Audited Closed Prior Art:**
  - `Bucket 17` & `Bucket 18` (`Bohr`): Single-kernel $L^{2q}$ Hölder / codim-1 Bohr drops (`>= 1/7`) and multi-mode Bohr dichotomy without an inverse theorem fail against flat spectra; Stage 36 `S36-1` gave GV floors for Bohr balls.
  - `Bucket 34`: Hard-core cluster expansions / Kikuchi / Bethe-Hessian fail past uniqueness threshold.
  - `Move 96 §5` (`B52`) & `Move 108 Track C`: Bounded-block product masks decay at $\lambda^{r/q}$; uniform/pseudorandom HOC seeds at $R > T$ have degree $\bar{d} \approx (3R/7)^n > 1.39665^n$ after expurgation of $d_H \le 0.265 n$, collapsing Turán/LLL/AKS to $7/3$ and Move 96 masks to $2.540958$.
- **Hidden Assumptions Broken in Move 109 Track 3:**
  - **(3a)** Replaces Lovász's $\vartheta(C_7^2 \boxtimes C_5^2) = 55.03$ relaxation with exact $K_2$-slice double-counting anchored on $\alpha(C_7 \boxtimes C_5^2) = 15 < \vartheta(C_7 \boxtimes C_5^2) = 16.588$, cutting the ceiling from `55` down to `52` unconditionally.
  - **(3c)** Breaks Track C's implicit pseudorandom premise behind $\bar{d} \approx (3R/7)^k$ via Fourier Parseval analysis, time-sharing (`T5`), Sinkhorn–Motzkin–Straus duality on non-uniform product-typical laws, and homomorphism rigidity for full-rank Regime-1 Bohr sets.

---

## 1. Target (3a): Exact $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \in \{51, 52\}$ & Symmetry-Reduction Audit

### Theorem 3A.1 ($K_2$-Slice Rigidity & Refutation of `>= 54`) `[proved (written proof) + computer-assisted (exact arithmetic)]`
1. **Exact $\alpha(C_7 \boxtimes C_5^{\boxtimes 2}) = 15$ (`computer-assisted (exact arithmetic)`):**
   Every independent set $S \subseteq V(C_7 \boxtimes C_5^{\boxtimes 2})$ corresponds to a length-$7$ cyclic sequence $(F_0, \dots, F_6)$ of independent sets in $C_5^{\boxtimes 2}$ such that $F_a \cap F_{a+1} = \emptyset$ and $F_a \cup F_{a+1}$ is independent in $C_5^{\boxtimes 2}$ for all $a \in \mathbb{Z}_7$.
   - Enumerating all independent sets of $C_5^{\boxtimes 2}$ yields exactly $1,411$ sets, collapsing to $17$ canonical orbits under $\mathrm{Aut}(C_5^{\boxtimes 2}) = D_5 \wr S_2$ (`200` symmetries).
   - Running exact $7$-step $(\max, +)$ dynamic programming across the $15,171$ compatible transitions yields exact maximum $\alpha(C_7 \boxtimes C_5^{\boxtimes 2}) = 15$ (independently confirmed in `0.19s` by OR-Tools CP-SAT on `wick` with vertex-transitivity pinning $(0,0,0) \in S$).
2. **$K_2$-Slice Ceiling (`proved (written proof)`):**
   For any graph $G$, $\alpha(K_2 \boxtimes G) = \alpha(G)$ because any independent set of $K_2 \boxtimes G$ projects injectively onto an independent set of $G$. Applying this to the seven adjacent slices $H_a := \{a, a+1\} \times \mathbb{Z}_7 \times \mathbb{Z}_5^2 \cong K_2 \boxtimes (C_7 \boxtimes C_5^{\boxtimes 2})$ inside $C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}$ gives $|S \cap H_a| \le 15$ for all $a \in \mathbb{Z}_7$. Summing over $a = 0, \dots, 6$ counts every vertex twice:
   $$2 |S| = \sum_{a=0}^6 |S \cap H_a| \le 7 \cdot 15 = 105 \implies \alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \le \lfloor 105 / 2 \rfloor = 52 < 54. \qquad \blacksquare$$
3. **Exact Structural Dichotomy at $|S| = 52$ (`proved (written proof)`):**
   Let $r_a := |S \cap (\{a\} \times \mathbb{Z}_7 \times \mathbb{Z}_5^2)|$ and $c_b := |S \cap (\mathbb{Z}_7 \times \{b\} \times \mathbb{Z}_5^2)|$. If $|S| = 52$, then $\sum_{a=0}^6 (15 - (r_a + r_{a+1})) = 105 - 104 = 1$, forcing a unique slice (say $a=6$, up to cyclic shift) to have $r_6 + r_0 = 14$ and all others $r_a + r_{a+1} = 15$. Thus $r_0 = r_2 = r_4 = r_6$ and $r_1 = r_3 = r_5 = 15 - r_0$, giving $4r_0 + 3(15-r_0) = 52 \implies (r_0, \dots, r_6) = (7, 8, 7, 8, 7, 8, 7)$ — and identically for $(c_0, \dots, c_6)$.

### Symmetry-Reduction Audit (Zero Unproved Symmetry Assumptions)
- **Transfer DP on $C_7 \boxtimes C_5^{\boxtimes 2}$:** Reducing the starting fiber $F_0$ to canonical orbit representatives under $D_5 \wr S_2$ is exact because $D_5 \wr S_2 \le \mathrm{Aut}(C_7 \boxtimes C_5^{\boxtimes 2})$ preserves $F_a \cup F_{a+1}$ independence and fiber cardinalities identically; moreover, we explicitly assert `len(seen_orbits) == 1411` so every single $C_5^{\boxtimes 2}$-IS is covered.
- **CP-SAT on $C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}$ (`[51, 52]`):** Only vertex-transitivity of $\mathbb{Z}_7^2 \times \mathbb{Z}_5^2$ (pinning $(0,0,0,0) \in S$) and exact $K_2$/$K_4$-slice bounds ($\le 15, \le 23, \le 7$) were imposed; maximal $2^4$-cliques cover all edges since $\omega(C_7) = \omega(C_5) = 2$. Lower bound `51` is independently verified with `0` conflicts; upper bound `52` rests unconditionally on Theorem 3A.1.

---

## 2. Target (3b): Verified $C_7^{\boxtimes d} \boxtimes C_5^{\boxtimes k}$ Gluing Records

### Mandatory 5-Line End-to-End Proof Skeleton (Theorem C3.2 / Lemma C3.1 Gluing)
1. **Growing-$n$ Family:** For $k=1$ (`C_7^d x C_5` witness $S$ of size $M$), one complementary gluing step along $H = C_5 \to \overline{C_5}$ ($h \mapsto 2h \bmod 5$) produces $S \bowtie_\sigma S \subseteq V(C_7^{\boxtimes 2d})$, taking tensor powers $(S \bowtie_\sigma S)^{\boxtimes t}$ ($n_t = 2dt \to \infty$). For $k=2$ (`C_7^d x C_5^2` witness $S_0$ of size $M_d$), iterating $S_{t+1} := S_t \bowtie_{\sigma_t} S_t \subseteq V(C_7^{\boxtimes 2^{t+1}d} \boxtimes C_5^{\boxtimes 2})$ yields $n_t = 2^t d \to \infty$, projecting onto the largest $C_5^{\boxtimes 2}$-fiber.
2. **Exact Zero-Conflict Validity:** Proved in Move 108 Theorem C3.2; additionally verified explicitly (`0` conflicts, `int8` vectorized check) on every raw witness and glued lift in `checks/check_track3_gluing_seeds.py`.
3. **Explicit Wrapping & Absorption Costs:** Averaging over $\sigma \in \mathrm{Aut}(C_5)$ costs factor $5^{-1}$ per gluing step; final pigeonhole fiber projection for $k=2$ costs constant factor $25^{-1}$.
4. **Asymptotic Cardinality Bound:** $|I_{2dt}| \ge \lceil M^2/5 \rceil^t$ ($k=1$) and $|I_{2^t d}| \ge \frac{1}{5}(M_d/5)^{2^t}$ ($k=2$).
5. **Limiting Root Rate:** $\Theta(C_7) \ge (M/\sqrt{5})^{1/d}$ ($k=1$) and $\Theta(C_7) \ge (M_d/5)^{1/d}$ ($k=2$).

### Record Ledger (`computer-assisted (exact arithmetic)`)

| Product | Vertices | Move 108 Best | Move 109 Verified | Exact Upper Bound | Glued Lift (`0` conflicts) | Rate $(M/5^{k/2})^{1/d}$ | Threshold for $> T$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_7^{\boxtimes 1} \boxtimes C_5^{\boxtimes 2}$ | $175$ | `15` (`OPT`) | **`15` (`OPT`)** | `15` (DP + CP-SAT) | `45` | `3.000000` | `17` (dead) |
| $C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}$ | $1,225$ | `51` | **`51`** | **`52` (Thm 3A.1)** | `521` in $C_7^4 \boxtimes C_5^2$ | `3.193744` | **`54` (RULED OUT)** |
| $C_7^{\boxtimes 3} \boxtimes C_5^{\boxtimes 2}$ | $8,575$ | `166` | `166` | `182` ($\vartheta$ / $K_2$-slice) | `5,517` in $C_7^6 \boxtimes C_5^2$ | `3.214001` | `174` |
| $C_7^{\boxtimes 2} \boxtimes C_5$ | $245$ | `23` (`OPT`) | **`23` (`OPT`)** | `23` (CP-SAT) | `106` in $C_7^4$ | `3.207166` | `24` (dead) |
| **$C_7^{\boxtimes 3} \boxtimes C_5$** | $1,715$ | `70` (warm `71`) | **`73`** | `80` ($K_2$-slice from `23`) | **`1,066` in $C_7^6$** | **`3.196043`** | `78` |
| **$C_7^{\boxtimes 4} \boxtimes C_5$** | $12,005$ | `230` (`23*10`) | **`234`** *(235 seen on wick)* | `270` ($\vartheta$) | **`10,981` in $C_7^8$** | **`3.198400`** | `253` |

*(Note: `10,981` in $C_7^{\boxtimes 8}$ exceeds $\lceil 234^2/5 \rceil = 10,952$ by $29$ via the optimal $\sigma \in \mathrm{Aut}(C_5)$ choice; current Lean/known $C_7^{\boxtimes 8}$ record remains $\ge 12,143$.)*

---

## 3. Target (3c): Low-Conflict-Degree Asymptotic Seeds ($\log \bar{d}(S_{k_n})/k_n = o(1)$)

Synthesized from two independent cross-family rounds (`gemini-4-neon-high` $\times$ `claude-opus-5-5-high`):

### 3.1 Foundational Equivalence & Fourier Identity (`proved (written proof)`)
Let $\bar{d}_{\mathrm{cl}}(S) := 1 + \bar{d}(S) = |S|^{-1}\#\{(x,y)\in S^2 : x-y \in \{-1,0,1\}^k\}$ and $\lambda(t) := 1 + 2\cos(2\pi t/7)$.
- **Theorem 3C.1 (Fourier Identity & Caro–Wei Equivalence):**
  1. $1 + \bar{d}(S) = \frac{1}{|S|7^k} \sum_{\xi \in \mathbb{Z}_7^k} |\widehat{\mathbf{1}_S}(\xi)|^2 \prod_{i=1}^k \lambda(\xi_i)$ (whose $\xi = 0$ term is $|S|(3/7)^k = (3R/7)^k$).
  2. Greedy minimum-degree deletion extracts an independent set $I \subseteq S$ of size $|I| \ge |S|/\bar{d}_{\mathrm{cl}}(S)$ in poly$(|S|)$ time. Hence a family of rate $R$ with $\bar{d}(S_k) = e^{o(k)}$ exists **iff** $\Theta(C_7) \ge R$, and unconditionally $c^*(\log R) \ge \log(R/\Theta(C_7)) \ge \log(R/\vartheta_7)$.

### 3.2 Refutation of the $(3R/7)^k$ Baseline via Time-Sharing `T5` (`proved` + `refuted`)
1. **5-Line Proof Skeleton (`T5`):** Fix a certified base set $I_d \subseteq \mathbb{Z}_7^d$ with $L_d := |I_d|^{1/d}$. For $R \in (L_d, 7)$, set $\beta := \frac{\log(R/L_d)}{\log(7/L_d)}$, $a_k := d\lfloor(1-\beta)k/d\rfloor$, $b_k := k - a_k$, and $S_k := I_d^{\otimes (a_k/d)} \times \mathbb{Z}_7^{\otimes b_k}$.
2. **Exact Conflict Degree:** Since $\bar{d}_{\mathrm{cl}}(I_d) = 1$ and $\bar{d}_{\mathrm{cl}}(\mathbb{Z}_7) = 3$, product multiplicativity gives $\bar{d}_{\mathrm{cl}}(S_k) = 3^{b_k}$ identically (zero cleaning loss).
3. **Rates:** With $L = T = 3.258858884021$:
   - At $R = 3.26$: $c^*(\log 3.26) \le 5.0308 \times 10^{-4} \implies \bar{d}_{\mathrm{cl}}(S_k) \le 1.00050321^k \ll 1.397143^k = (3R/7)^k$ (over $660\times$ smaller exponent).
   - At $R = \vartheta_7$: $c^*(\log \vartheta_7) \le 0.025700 \implies \bar{d}_{\mathrm{cl}}(S_k) \le 1.02603302^k$.
   - Even unconditionally from $d=4, \alpha=108$: $\bar{d}_{\mathrm{cl}} \le 1.0160^k \ll 1.397^k$ at $R = 3.26$.
   - **Calibration on $C_5$:** With $d=2, I_2 = \{(x, 2x)\}$, $L_2 = \sqrt{5}$ gives $\bar{d} \equiv 0$ identically at $R = \sqrt{5}$.

### 3.3 Exact Structured-Family Converses & `C_5`-vs-`C_7` Separation

| Structured Seed Family $S_k \subseteq \mathbb{Z}_7^k$ | Sharpest Proved Lower Bound on $\frac{1}{k}\log \bar{d}_{\mathrm{cl}}(S_k)$ | Value at $R = 3.26$ | Status & First Unproved Step |
|---|---|---|---|
| **Single-letter product-typical** $T_k(\mu)$ | $\log(R/3)$ (**exact** on $[3, 3\cdot 2^{1/3}]$; Sinkhorn–Motzkin–Straus Thm) | **`0.083115`** ($1.08667^k$) | **`proved (written proof)`** |
| **Block-$b$ product-typical** $T_{k/b}(\mu_b)$ | $\log R - \frac{1}{b}\log \alpha(C_7^{\boxtimes b})$ | `0.03043` ($b=2$), `0.01622` ($b=3$) | **`proved (written proof)`** |
| **Linear cosets** $x_0 + V \le \mathbb{F}_7^k$ | $\max(0, \log(R/\Theta_{\mathrm{lin}}(C_7))) \ge \max(0, \log(R/\vartheta_7))$ | `0` uncond. ($>0$ iff $\Theta_{\mathrm{lin}} < 3.26$) | **`proved`**. Open: $\Theta_{\mathrm{lin}} \le 3.26$ |
| **Full-rank Regime-1 Bohr ($\bar{d}=0$)** | **$\bar{d}(B)=0 \implies m=k,\; R = 3$** (Homomorphism Rigidity) | **Infeasible ($R=3$ sharp)** | **`proved (written proof)`** |
| **Full-rank Regime-1 Bohr (covering pivot or $m=1$)** | $\bar{d}_{\mathrm{cl}}(B) \ge 3^{k-m} = (R/3)^{k \ln 3 / \ln(7/3)}$ (sharp: $B_{10}^r$) | **`0.107767`** ($1.11379^k$) | **`proved`** (general case = Cube–Cover Conj.) |
| **Full-rank Regime-1 Bohr ($m=2, k=3,4$)** | $\bar{d}_{\mathrm{cl}}(B) \ge 3^{k-m}$ (`114,912` full-rank at `(2,3)`; `2,930,256` lossless row-0 reps = `1,224×2,394` covering all `5,745,600` full-rank of `5,764,801` total at `(2,4)`) | Verified (`min = 3, 9`) | **`computer-assisted (exact arithmetic)`** |
| **Bohr Regime-2 (full rank)** & **Sublinear rank** | $\log(5/\vartheta_7)$ (Regime 2), $\log(7/\vartheta_7)-o(1)$ (sublinear) | `0.41018` ($1.5071^k$), `0.74665` ($2.1099^k$) | **`proved (written proof)`** |
| **Irreducible SFT (with confusable diamond)** | $c(X) \ge \rho \log 2 > 0$ (Diamond Lemma; converse **refuted**) | $> 0$ | **`proved`** (converse **`refuted`**) |
| **Overlap-1 SFT ($\bar{d}(S_2)=0$)** | Rate $\le \alpha(C_7) = 3 < 3.26$ | **Infeasible** | **`proved (written proof)`** |
| **$C_5^{\boxtimes k}$-glued IS** ($k \in \{1,2\}$) | $|S| \le \alpha(C_5^{\boxtimes k})\bar{\chi}_f(\Gamma)$ (gain $\le \bar{\chi}_f(\Gamma)/\alpha(\Gamma)$) | Constant $5/4$ at fixed $k$ | **`proved (written proof)`** |

- **Two Barriers for General Cube–Cover (`proved`):** Neither any Fourier-nonnegative dual kernel $G \le \mathbf{1}_{I^k}$ ($\widehat{G} \ge 0$) nor any unstructured $2^k$-point bound in $\mathbb{F}_7^m$ can force $\bar{d}_{\mathrm{cl}}(B) > 1 + (R/\vartheta_7)^k$ below $\vartheta_7$; closing Cube–Cover for non-covering pivots requires using the additive conservation structure $\Psi \circ L$ directly.
- **`C_5` Calibration Separation (`proved`):** $\vartheta(C_5)^2 = 5 \in \mathbb{Z}$ and $V_2 = \ker(1,2) \le \mathbb{F}_5^2$ achieves $\bar{d} = 0$ at rate $\sqrt{5}$ (and $\overline{C_5} \cong C_5$ enables `RADIUS` / keyed-flat trees with $\bar{d}=0$), whereas $\vartheta_7^3 + 7\vartheta_7^2 - 49\vartheta_7 + 49 = 0$ has conjugates $\{3.3177, 1.2741, -11.5918\}$ of distinct moduli so $\vartheta_7^m \notin \mathbb{Q}$ and $\vartheta_7$ is not weak Perron (ruling out exact finite or sofic saturation of $\vartheta_7$, while remaining capacity-neutral below $\vartheta_7$).

---

## 4. Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error research/08_open_exploration/2026-12-31_move109-direct-breakthrough-strike/checks/check_track3_gluing_seeds.py
```
