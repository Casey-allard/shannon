# Chair T1 Memo — Brutal Algebraic & Operator-Theoretic Audit (Convocation 11)

_Chair: **T1 — Algebraic Operator Theorist** · Date: 2026-12-25 · Anchor: `origin/main` `43c46a775` (post-Move 46)_  
_Scope: Audit Moves 41–46 (`H_9^k`/`H_12^k`, `M_k(1/k)`, `B49`/`Q_H`/`Q_H^+`, `Cay(S_7)`), `51` closed buckets, `S1–S6`, and Stage 29 prior art (`S29_A_TRACIAL_SPECTRUM.md`). Zero sugarcoating; zero quit talk; strict zero-matmul discipline._

---

## Executive Verdicts (TL;DR)

1. **`H_9^4` / `H_12^3` Schrijver dual polish (`M43-B`, `M44-C`, `M45-C`, `M46-B`, `M46-C`) is a seductive finite-`k` / wrong-direction trap.** Worse than previously flagged: $\vartheta'$ is **supermultiplicative** under $\boxtimes$ ($\Theta_{\mathrm{Sch}}(G) = \sup_k \vartheta'(G^{\boxtimes k})^{1/k}$), so a finite-$k$ dual upper bound on $\vartheta'(H_9^{\boxtimes k})$ does **not** even upper-bound $\Theta_{\mathrm{Sch}}(H_9)$; `M_k(1/k)` gives **constant** $k\ln(\vartheta/\mathrm{rt}_k) \equiv c_1 = 0.001516$ ($\mathrm{rt}_k \to \vartheta(H_9)$ at $O(1/k)$); `H_9 \le H_{12} \le C_7` goes the **wrong direction**; and $\Theta_{\mathrm{Sch}}(C_7) \equiv \vartheta(C_7)$ **identically** (`B10`, `X_0(C_7) \ge 0`). **Even empirically, `c_4 - c_3` drops by more than half vs `c_3 - c_2` (`0.000592` raw / `0.000380` cert vs `0.001368`), and `H_12` decays twice as fast at `k=2` (`c_2/(2c_1) = 0.8847` vs `0.9736`).** Retire further `H_9^4`/`H_9^5`/`H_12^3` dual polishing as a $\Theta(C_7)$ track.
2. **Prior-art blind spot caught in `M41-A` / `M42-A` / `M43-B` (`B49`):** Moves 42–43 re-polished `B49` 3-color synchronous `NPA-2` bounds (`C_7^2: 10.4507`, `Cbar_7^2: 4.240064`), **missing that Stage 29 `Thm S29-A1.2` already dual-certified strictly tighter full-word `Tracial-NPA_2` bounds** (`C_7^2: 10.063046 [UB 10.067017]`, `Cbar_7^2: 4.054443 [UB 4.054515]`, closing `93.7%` and `87.9%` of the gap to integer $\alpha$!). Meanwhile, fixed-level `Tracial-NPA_k` is $\boxtimes$-**supermultiplicative** (`Thm S29-A1.5`), and `B49`'s `C_7^d` core decays faster than `3/7` (`r_{2\to 3} = 0.4142 < 0.4286`, `Move 2`), while `V_d(C_7)` collapses at `r_{3\to 4} \le 0.00195` (`Move 32`).
3. **`Cay(S_7, S_{30})` (`M41-C`) is cleanly DEAD** (`lp_lb = 629.999979` vs `630.0`, `res=0.0`), killing shift-gap universality. Even if positive, it only bounds an induced $5{,}040$-vertex slice of $C_7^7$.
4. **Honest `S3` status:** After `51` closed buckets, `ConicSubmultCollapse.lean`, `B16`, `B38`, `B39`, `B29`, `B32`, `B47`, `S29-A2.1`, and `S29-A1.5`, **no finite-dimensional matrix cone, finite positive-map family, submodular rank, or fixed-degree moment hierarchy escapes `S3`.** Only two algebraic mechanisms remain genuinely open: **`T1-1`** (test whether Stage 29's *full* `Tracial-NPA_2` beats `B27/B44`'s `3/7` and `2/7` rates on $C_7^3$ and $\overline{C_7}^3$, before assuming fixed-$k$ tracial hierarchies are dead) and **`T1-2`** (non-factorizable void-complement $W(y) = I - F(y)$ operator-correlation defect breaking `Thm S29-A1.5`).

---

## 0. Prior-Art Search Log (`AGENTS.md` Rule 2)

Executed before analysis/proposals:
- `scripts/atlas_query.py --open-seams` → Open Seams `S1–S6`.
- `scripts/atlas_query.py --search` (single-term queries): `Schrijver` (`B10`), `NPA` (`B49, S2, S5`), `Q_H` (`B48, S4`), `Vrana` (`B36, B37`), `positive map` (`B03, B04, B39`), `co-homomorphism` (`B37, S4`), `rank` (`B02, B06, B16`), `Lasserre` (`B25, B27`), `non-commutative` (`B16`), `asymptotic spectrum` (`B36, B37`), `tracial` (`B49`). Also inspected `docs/OBSTRUCTION_MATRIX.json` for `B3, B4, B10, B13, B15, B16, B27, B29, B32, B33, B38, B39, B43, B44, B46, B47, B48, B49, B50, B51`.
- `scripts/archive_search.py`: `B16`, `B38`, `B39`, `B43`, `B49`, `Cay(S_7)`, `odd-F1`, `supermultiplicative`, `T1-1*-NoGo`, `alpha_qc`, `Theta_Sch`, `theta'(G`, `Krein`, `free probability`, `Voiculescu`, `sofic`, `Zuiddam`, `Stahlke`, `Duan`, `Hecke`, `spherical function`, `p-adic`, `Grothendieck`, `commutative-rigid`, `completely copositive`.
  - **Key hits:** `docs/BREAKTHROUGHS.md` §3.1–3.8 (`ConicSubmultCollapse.lean` — all-power copositive $\implies$ $\frac12(M+M^T)\succeq 0$ or $M\ge 0$; `Theta(Cbar_7) >= 2.056599`, `Theta_lin(Cbar_7) = 7^{1/3}`) and `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md` (`Thms S29-A1.1–A1.5, S29-A2.1–A2.3, S29-A3.1–A3.2`).

---

## 1. Brutal Audit of `H_9^k` & `H_12^k` Wedderburn Polish (`M43-B`, `M44-C`, `M45-C`, `M46-B`, `M46-C`)

### 1.1 Exact Direction / Multiplicativity Error Check

Recall the primal and dual of Schrijver's $\vartheta'$:
$$\vartheta'(G) = \max\{\langle J, B\rangle : B \succeq 0,\; B \ge 0,\; \operatorname{tr}(B) = 1,\; B|_{E(G)} = 0\} = \min\{t : Z \succeq J,\; Z_{\mathrm{diag}} = t,\; Z|_{\overline{E}(G)} \le 0\}.$$

For any feasible primal matrices $B_G, B_H$, $B_G \otimes B_H$ is PSD, entrywise $\ge 0$, unit-trace, and zero on all edges of $G \boxtimes H$. Hence **$\vartheta'$ is $\boxtimes$-supermultiplicative** (just like $\alpha$!):
$$\alpha(G^{\boxtimes k}) \le \vartheta'(G^{\boxtimes k}) \le \vartheta(G^{\boxtimes k}) = \vartheta(G)^k, \qquad \vartheta'(G \boxtimes H) \ge \vartheta'(G)\,\vartheta'(H).$$

By Fekete's lemma, $\Theta_{\mathrm{Sch}}(G) := \lim_{k\to\infty}\vartheta'(G^{\boxtimes k})^{1/k} = \sup_{k\ge 1}\vartheta'(G^{\boxtimes k})^{1/k}$ exists and satisfies $\Theta(G) \le \Theta_{\mathrm{Sch}}(G) \le \vartheta(G)$.

Three fatal consequences for `H_9^4`, `H_9^5`, and `H_12^3` dual polishing:

1. **Dual upper bounds on finite $k$ cannot certify $\Theta_{\mathrm{Sch}}(H_9) < \vartheta(H_9)$.** A dual certificate $\vartheta'(H_9^{\boxtimes k}) \le U_k < \vartheta(H_9)^k$ only bounds power $k$; because $\vartheta'$ is *supermultiplicative*, $\mathrm{rt}_k = U_k^{1/k}$ is NOT an upper bound on $\Theta_{\mathrm{Sch}}(H_9) = \sup_{m\ge 1}\vartheta'(H_9^{\boxtimes m})^{1/m}$. Only an all-$k$ dual family with **linear** log-gap $c_k := k\ln(\vartheta / \mathrm{rt}_k) \ge c\,k$ ($c > 0$) could certify $\Theta_{\mathrm{Sch}}(H_9) < \vartheta(H_9)$.
2. **`M_k(1/k) \ge J_{9^k}` (`M43-B`) and `M_k(1/k) \ge J_{12^k}` (`M46-B`) prove ZERO asymptotic gap.** Because $\min H_0[\mathrm{diag}\cup E] = +0.065580 > 0$ (`H_9`) and $+0.011479 > 0$ (`H_12`), the analytic dual $M_k(1/k) = \frac1k \sum_j H_0^{\otimes j}\otimes H_1'\otimes H_0^{\otimes(k-1-j)}$ achieves exact diagonal $\vartheta^{k-1}\vartheta'$, giving:
   $$\mathrm{rt}_k^{M_k} = \vartheta \cdot \left(\frac{\vartheta'}{\vartheta}\right)^{1/k} = \vartheta \exp\!\left(-\frac{c_1}{k}\right) \xrightarrow{k\to\infty} \vartheta, \qquad c_k^{M_k} \equiv c_1 = 0.001516\;(\text{constant in }k!).$$
   In fact, `M43-B` itself verified $b_2 = 0$ is optimal for the 2-factor $D_E$ perturbation at every $k$, and `M46-B`'s `S_3` solve (`250/30,627` sparse orbits) collapsed right back to $\vartheta(H_{12})^3 = 36.420180$.
3. **Exact `k`-scaling arithmetic refutes naive "linear `k*gap`!" optimism.** Computing exact $c_k := k\ln(\vartheta / \mathrm{rt}_k)$, increment $\Delta c_k := c_k - c_{k-1}$, and fraction of linear growth $c_k / (k c_1)$ directly from the `M41-C`, `M43-B`, `M44-C`, `M45-C`, `M46-B`, `M46-C` JSON receipts:

| Graph | $k$ | Source / Scope | $\mathrm{rt}_k$ | $k(\vartheta - \mathrm{rt}_k)$ | $c_k = k\ln(\vartheta/\mathrm{rt}_k)$ | $\Delta c_k$ | $c_k / (k c_1)$ |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **`H_9`** (`\vartheta=3.31353862`) | `1` | `M43-B` exact $\vartheta'$ | `3.30851852` | `0.005020` | `0.001516` | — | **`1.0000`** |
| **`H_9`** | `2` | `M41-C` full SDP | `3.30865128` | `0.009775` | `0.002952` | `+0.001436` | **`0.9736`** |
| **`H_9`** | `2` | `M41-C` `odd-F_1` | `3.30869933` | `0.009679` | `0.002923` | — | `0.9640` |
| **`H_9`** | `3` | `M41-C` full SDP | `3.30877007` | `0.014306` | `0.004320` | `+0.001368` | **`0.9500`** |
| **`H_9`** | `3` | `M41-C` `odd-F_1` | `3.30885656` | `0.014046` | `0.004242` | — | `0.9327` |
| **`H_9`** | `4` | `M46-C` all-`F_1` **raw (uncert.)** | `3.30947200` | `0.016266` | `0.004912` | **`+0.000592`** | **`0.8104`** |
| **`H_9`** | `4` | `M45-C` `Z_4^*+odd-F_1+E2` **cert** | `3.30964690` | `0.015567` | `0.004701` | **`+0.000380`** | **`0.7756`** |
| **`H_9`** | `4` | `M35-A/M45-C` `Z_4^*` cert | `3.30967333` | `0.015461` | `0.004669` | `+0.000349` | `0.7704` |
| **`H_9`** | `4` | `M46-C` all-`F_1` conserv. cert | `3.30981365` | `0.014900` | `0.004499` | `+0.000179` | `0.7420` |
| **`H_9`** | `4` | `M45-C` `odd-F_1+E2` cert | `3.31009576` | `0.013771` | `0.004158` | `-0.000162` | `0.6857` |
| **`H_9`** | `4` | `M44-C` `odd-F_1` only cert | `3.31039404` | `0.012578` | `0.003798` | `-0.000522` | `0.6263` |
| **`H_12`** (`\vartheta=3.31472348`) | `1` | `M46-B` exact $\vartheta'$ | `3.31093041` | `0.003793` | `0.001145` | — | **`1.0000`** |
| **`H_12`** | `2` | `M46-B` `S_2` cert | `3.31136761` | `0.006712` | `0.002026` | `+0.000881` | **`0.8847`** |
| **`H_12`** | `3` | `M46-B` `S_3` (`250/30,627` orbs) | `3.31472392` | `-0.000001` | `0.000000` | — | — |

**Exact margin accounting on `H_9^4`:** $\vartheta(H_9)^4 = 120.550259$, $\vartheta'(H_9)^4 = 119.821370$ (linear margin `0.728890`). `M45-C`'s best certified bound (`119.984915`) preserves `77.56%` of linear margin (losing `22.44%`); `M46-C`'s raw uncertified `119.959563` preserves `81.04%` (losing `18.96%`). **Crucial caveat:** `M46-C` only freed `1,100` `F_1` orbits on top of `Z_4^*` while leaving `62,055` other orbits frozen, so we still do **not** know exact $\vartheta'(H_9^4)$ — **however**, at $k=3$, `odd-F_1` alone captured `98.2%` of the gap, whereas at $k=4$ `M46-C`'s *all*-`F_1` raw increment $\Delta c_4 = 0.000592$ is **less than half** of $\Delta c_3 = 0.001368$. Even more tellingly, on `H_12`, $c_2/(2c_1) = 0.8847$ falls **4.4× faster** than `H_9`'s `0.9736` (dropping `0.1153` vs `0.0264` in a single step!). That is **classic concave saturation** toward a finite constant $c$ (or slow sublinear $c_k = o(k)$), **not** verified linear growth.

### 1.2 Can `Theta_Sch(H_9) < vt(H_9)` Inform $\Theta(C_7)$ Under *Any* Theorem?

**Be ruthless: NO direct theorem connects them.**
- Co-homomorphism direction: $H_9 \le H_{12} \le C_7$ implies $\Phi(H_9) \le \Phi(C_7)$, which only bounds $C_7$ from **below** (useless since $\alpha(H_9^k)^{1/k} \le \vartheta(H_9) < 3.317667$ and even $\Theta(H_9) < 3.3135$ is already compatible with $\Theta(C_7) = \vartheta(C_7)$!).
- $\Theta_{\mathrm{Sch}}$ itself is **strictly blind** on $C_7$: because $X_0(C_7) \ge 0$ (`B10`), $X_0(C_7)^{\otimes k}$ is primal-feasible for $\vartheta'(C_7^{\boxtimes k})$ for every $k \ge 1$, so **$\Theta_{\mathrm{Sch}}(C_7) = \vartheta'(C_7^{\boxtimes k})^{1/k} = \vartheta(C_7)$ identically!**
- As a "proof-of-concept that a non-multiplicative regularization separates from $\vartheta$": we already knew that since Haemers (1979) on $G_{27}$ ($\Theta \le 7 < 9 = \vartheta$) and Schrijver (1979) at $k=1$ ($\vartheta'(H_9) = 3.3085 < 3.3135$).
- **The ONLY narrow role `H_9` could play** is as a **toy calibration lab** for how `Z_2^k`-graded parity sectors behave inside an SDP dual — **NOT** as a Branch B theorem on $\Theta(C_7)$. **Zero further `wick` budget should go to `H_9^4`, `H_9^5`, or `H_12^3` dual polishing** unless tied to an explicit global functional escaping `B10+B16+B38+B39`.

---

## 2. Audit of `B49 / Theta_tr / Cbar_7^2`, `Q_H / Q_H^+`, and `Cay(S_7, S_{30})` (`M41-A/C`, `M42-A`, `M43-B`)

### 2.1 Major Prior-Art Catch: `B49` (`M42-A`, `M43-B`) Rediscovered a *Weaker* Subset of Stage 29 `Thm S29-A1.2`

Comparing Moves 41–43's `B49` (3-color synchronous `NPA-2`, `[EXT-CONIC] CLARABEL` with `chordal_decomposition_enable=False`) directly against **Stage 29 `Thm S29-A1.2–A1.3`** (`S29_A_TRACIAL_SPECTRUM.md`, full $P_x P_{x+d}$ real-reduced `Tracial-NPA_2` with ironclad PSD dual certificates):

| Graph | $\alpha$ | $\vartheta^d$ | **Stage 29 `Tracial-NPA_2`** (`UB_cert`) | `Move 2` `core_NPA2` | `M42-A`/`M43-B` `B49` | `Move 32` `V_d` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_7^1`** | `3` | `3.317667` | `3.000000` (`exact`) | `3.000000` | `[3.0, 3.000011]` | `3.000000` |
| **`C_7^2`** | `10` | `11.006916` | **`10.063046` (`10.067017`, `-8.58%`)** | `10.302820` (`-6.40%`) | `[10.450702, 10.450769]` | `10.614919` (`-3.56%`) |
| **`Cbar_7^2`** | **`4`** (exact) | `4.451747` | **`4.054443` (`4.054515`, `-8.92%`)** | — | `[4.2400638, 4.2400639]` (`-4.76%`) | — |
| **`C_7^3`** | `33` | `36.517283` | `Tracial_NC` (deg-3 only): **`35.243657` (`-3.49%`)** | `35.549779` (`-2.65%`) | — | `36.321922` (`-0.53%`) |
| **`Cbar_7^3`** | `<=9` | `9.3928` | `Tracial_NC` (deg-3 only): **`8.986659` (`-4.32%`)** | — | — | — |
| **`C_7^4`** | `>=108` | `121.152180` | *uncomputed* | *uncomputed* | *uncomputed* | **`>= 121.15050` (`conv 121.15218`)** |

**Exact verification notes:**
- Verified independently via zero-matmul bitmask Bron–Kerbosch: **`alpha(Cbar_7^2) = 4` exact**.
- On `Cbar_7^2`, `M43-B`'s `B49` root `2.0591415 < vt(Cbar_7) = 2.1099163` (`def = 4.755%`, `r_{1\to 2} = 0.9128` vs `C_7`'s `r_{1\to 2} = 0.6681`, `r_{2\to 3} = 0.4142`) is **NOT** a `W32.3` violation — it is simply a finite-$d=2$ deficit above $\alpha(\overline{C_7}^2)^{1/2} = 2.0$ (and `2.0591415 * 3.232765 = 6.6567 < 7.0`, matching $\alpha(C_7)\alpha(\overline{C_7})=6<7$). Moreover, **`docs/BREAKTHROUGHS.md` §4.1 already certifies $\Theta(\overline{C_7}) \ge 2.056599$** (`> 2.013565 = 4.054443^{1/2}`!).
- **Crucial algebraic distinction (`alpha_tr` vs `W32.3`):** Because $\Theta_{\mathrm{tr}}$ is **supermultiplicative** (NOT submultiplicative!) and obeys $\Theta_{\mathrm{tr}}(G) \le \vartheta(G)$ for *all* $G$, proving $\Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$ does **not** force $\Theta_{\mathrm{tr}}(\overline{C_7}) > \vartheta(\overline{C_7})$; instead it forces **strict supermultiplicativity** $\Theta_{\mathrm{tr}}(C_7)\Theta_{\mathrm{tr}}(\overline{C_7}) < 7 = \Theta_{\mathrm{tr}}(C_7\boxtimes\overline{C_7})$, exactly analogous to Haemers $G_{27}$ ($\Theta(G_{27})\Theta(\overline{G_{27}}) \le 21 < 27$).
- **Does `B49` have asymptotic leverage escaping `B27`/`B38`/`B39`?**
  - **At fixed level $k = O(1)$: NO.** `Thm S29-A1.5` **proved** fixed-level `Tracial-NPA_k` is $\boxtimes$-supermultiplicative for *every* $k \ge 1$. `Move 2` proved all `406` `t`-coeffs vanish on $C_7^3$ with `r_{2\to 3} = 0.414179 < 3/7 = 0.428571` (`B27`/`B44` uncoupled conditioning rate). Note also that `B49` `Q_H` / `Q_H^+ = 4.000` (`M41-A`) is strictly a single-power $\alpha_{qc}(Q_H) = 4$ certificate (`chordal_decomposition_enable=False` fixed the Rust chordal SVD panic, which was good engineering hygiene, not a $\Theta(Q_H)$ bound!).
  - **The ONE untested fixed-$k$ check worth running once:** Stage 29's *full* `P_x P_{x+d}` real-reduced `Tracial-NPA_2` (which beat `B49` by `0.24–0.39` on $C_7^2$ and `0.186` on $\overline{C_7}^2$!) has **never** been evaluated at $d=3$ (`C_7^3`, `Cbar_7^3`) to measure its true $r_{2\to 3}$ vs `3/7` and `2/7`!
- **`Q_H` / `Q_H^+` (`M41-A`):** `Q_H^+` (`deg=32, 16 non-edges, alpha=4, vt=vt'=5.216755, 17 <= alpha^2 <= 21`) is a clean refinement of `Q_H` (`deg=26`), because $Q_H^+ \supseteq Q_H$ means any $\alpha((Q_H^+)^k)^{1/k} \to \vartheta(Q_H)$ automatically implies $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ (`one-way!`). Note `Z_7^4` LP stayed at exact `27.214530 = vt^2` for both.
- **`Cay(S_7, S_{30})` (`M41-C`):** Cleanly **KILLED** universality of `Cay(S_5, S_{12})`'s `3.33%` shift gap (`lp_lb = 629.999979` `drop=False` vs `629.999999` `drop=True`, `res=0.0`). Permanently close this detour.

---

## 3. Audit of `S3` & Genuinely Open Algebraic Space (After `B16 + B38 + B39 + S29`)

### 3.1 What Is Sealed Unconditionally (Do NOT Re-Propose)

| Wall | Exact Sealed Class |
| :--- | :--- |
| **`ConicSubmultCollapse.lean`** (`BREAKTHROUGHS.md` §3.2) | Any real matrix $M$ with $M^{\otimes k} \in \mathrm{COP}$ for all $k \ge 1$ satisfies $\frac12(M+M^T)\succeq 0$ or $M\ge 0$. **Kills `StabCOP` / all-power copositive cones.** |
| **`B10`** | $\vartheta', \vartheta^+, \mathrm{DNN}^*, \mathrm{PPT}^*$, Clifford, 3-tensor $\|\cdot\|_\pi$; also $\Theta_{\mathrm{Sch}}(C_7) \equiv \vartheta(C_7)$. |
| **`B16`** | Fractional/non-commutative Haemers over every field, skew field, and $\mathrm{II}_1$ factor ($\ge 3.5$). |
| **`B27` / `B44` / `Move 2` / `Move 32`** | Fixed-$k$ Lasserre/Terwilliger, uncoupled conditioning $k(d)=o((7/3)^d)$, `core_NPA2` ($r_{2\to 3}=0.4142$), `V_d` ($r_{3\to 4}\le 0.00195$). |
| **`B29` / `B32` / `B38` / `B39` / `B47`** | CB/Paulsen/Haagerup/Kosaki; Vinberg/octonion/Max-Rains/power/exp; all $CP\subseteq K\subseteq S_+$ and $S_+\subseteq K$ sandwiches; all finite positive-map cones $\mathrm{PSD}+\sum(\mathrm{id}\otimes\Phi_j^*)(\mathrm{PSD})$; clique-space `W` duals. |
| **`S29-A1.4` / `A1.5` / `A2.1` / `A2.3`** | Twisted $C^*_\theta(\mathbb{Z}_7^n)$ (fails `G1`: $\le 7 < 10$); fixed-$k$ `Tracial-NPA_k` ($\boxtimes$-supermultiplicative); all Schatten-$L^p(\tau)$ bilinear norms ($\ge |V|/\vartheta(\overline{G})$ for all $p\in(1,\infty]$); $k\ge 3$ tensor-preserved polynomial vanishing (collapses to $k=2$). |

### 3.2 Two Sharp, Non-Duplicate, Falsifiable Mechanisms (Moves 47–49)

> **Honest framing:** Because of the wall table above, **no finite-level cone or rank functional** survives in `S3`. The only way past `B16+B38+B39+B27+S29-A1.5` is either **(1) a non-conditioning asymptotic tracial hierarchy ($k(d)\to\infty$)** or **(2) a non-factorizable operator object breaking `S29-A1.5` across all $n$**.

#### Mechanism `T1-1` (`S2 × S3` — Kill-or-Lift Test of Stage 29's Full `Tracial-NPA_2` at $d=3$)
- **Exact closed buckets & assumptions broken:** Breaks `M41-A/M42-A/M43-B` (`B49`)'s strictly weaker 3-color synchronous basis by restoring Stage 29 `Thm S29-A1.2`'s full real-reduced `P_x P_{x+d}` cyclic-commutator basis (`Thm S29-A1.1` opposite-algebra symmetrization kills $\operatorname{Im}\tau \equiv 0$ at all degrees!), and directly tests whether `B27`/`B44`'s uncoupled conditioning rates (`3/7 = 0.4286` on $C_7$, `2/7 = 0.2857` on $\overline{C_7}$) kill `Tracial-NPA_2` too.
- **Zero-matmul / `[EXT-CONIC]` test (Move 47):** Use pure zero-matmul `uint8`/bitmask `B_3`-Wedderburn orbit folding to build the real-symmetric `Tracial-NPA_2` blocks for **`C_7^3`** (`343v`, `L=317`) and **`Cbar_7^3`** (`343v`), then solve via `[EXT-CONIC] CLARABEL` (`chordal_decomposition_enable=False`) or `SCS` + exact PSD dual projection (`S29-A1.2`).
- **5-Graph Calibration Quartet:** `C_5`: `alpha_tr(C_5)=2` (single-power `G1` exception; `C_5^2=5.000000` exact); `C_5^4` KF & `C_5^6 I_3(f)`: `>= 25, >= 125` (valid capacity); `W32.3`: supermultiplicative capacity (`<= vartheta` globally, does NOT violate `W32.3`!); `G_27`: `<= 7 < 9` exact.
- **Decisive falsifier:**
  - If $r_{2\to 3}(C_7) \le 3/7 = 0.4286$ **and** $r_{2\to 3}(\overline{C_7}) \le 0.45$, **fixed-level `Tracial-NPA_2` is empirically dead** — closing `S2` permanently and shifting focus solely to growing-degree $k(d)\to\infty$ or `T1-2` / `S4`.
  - If $r_{2\to 3}$ **significantly exceeds** `3/7` (on `C_7`) or `2/7` (on $\overline{C_7}$), extract the dual SOS weight on the chiral knight frequency $\xi=(1,2,\dots)$ (`C_4` cyclic-commutator flux from `S29-A1.2`) to attempt an all-$d$ lifting!

#### Mechanism `T1-2` (`S3 × S1` — Non-Factorizable Void-Complement `W(y) = I - F(y)` & Degree-4 Non-Commuting `Gowers-U^3` Defect)
- **Exact closed buckets & assumptions broken:** Directly breaks **`Thm S29-A1.5`** (fixed-level supermultiplicativity of `F`-only SOS) and **`B47`** (clique-space linear `W` duals, which collapsed to $\bar\chi_f / \vartheta$): in any $\mathrm{II}_1$ factor $(\mathcal{M},\tau)$, the $2^n$-cube projection $F(y) := \sum_{x\in y-\{0,1\}^n} P_x$ is an idempotent projection (`F^2 = F`, $\mathbb{E}[\tau(F)] = (2/7)^n \sum\tau(P_x) \le 0.94790^n$) that factors ($F_{12} = F_1\otimes F_2$), whereas its **void complement** $W(y) := I - F(y)$ **does not factor** ($W_{12} = W_1\otimes I + F_1\otimes W_2$; `S29-A3.1`). Combining $W(y)$ with **non-factorizable degree-4 `Gowers-U^3` / commutator negativity** (`S29-B3`) escapes `B16` (non-submodular), `B38` (no $CP\subseteq K\subseteq S_+$ cone), `B39` (non-positive-map), and `B27` (acts globally on $2^n$-cubes, not $k=O(1)$ vertices!).
- **Strict zero-matmul test (Move 48):** Pure `uint8 Z/256Z` + bitwise XOR/popcount + `Rader-7` butterflies (`AST: 0` violations) measuring the exact `W(y)` overlap spectrum, **signed degree-4 `U^3` cube-commutator energy**, and `S29-A3.2`'s all-$n$ non-commutative $J_3$ odd–even balance on:
  - Calibration Quartet: **`C_5^2` (`I_5`), `C_5^4` (`KF_chiral`), `C_5^6` (`I_3(f)`), `G_27`** (must show `0` spurious separation!).
  - `C_7` witnesses: `I_10, I_33, I_108, I_367, I_1120, I_3686, I_12143`, `H_3` (`C_7^3`), and `P_4/P_5` `u_1`-face minimizers (`M41-B`, `M44-A`).
- **Decisive falsifier:** If the normalized `W(y)` / `U^3` defect decays exponentially with $n$ toward `C_5^4 KF` / `C_5^6 I_3(f)` or vanishes on `P_4/P_5` minimizers, close `S29-A3.1`/`B3`'s `W(y)` interface cleanly — leaving `S1` (`Phi_Sh`/`R_phi`) and `S4` (`Q_H`/`Q_H^+`) as the sole unrefuted frontiers.

---

## 4. Direct Answers to the 3 Brutal Trajectory Audit Questions

1. **Finite-`k` / Wrong-Direction Trap Audit (`H_9^4`, `H_9^5`, `H_12^3`):**  
   **YES — it is a seductive finite-`k` / wrong-direction polish trap.** $\vartheta'$ is *supermultiplicative* ($\Theta_{\mathrm{Sch}} = \sup_k \vartheta'(G^{\boxtimes k})^{1/k}$), so finite-$k$ dual bounds do not upper-bound $\Theta_{\mathrm{Sch}}(H_9)$; `M_k(1/k)` locks $c_k \equiv c_1 = 0.001516$ ($\mathrm{rt}_k \to \vartheta(H_9)$); `H_9 \le H_{12} \le C_7` points the wrong way; $\Theta_{\mathrm{Sch}}(C_7) \equiv \vartheta(C_7)$ (`B10`); and exact $c_k = k\ln(\vartheta/\mathrm{rt}_k)$ shows $\Delta c_4$ dropping by $>55\%$ vs $\Delta c_3$ on `H_9` (`0.000592` raw / `0.000380` cert vs `0.001368`) and `H_12` falling `4.4×` faster already at `k=2` (`0.8847` vs `0.9736`). **Stop spending `wick` hours polishing `H_9^4`/`H_9^5`/`H_12^3`.**

2. **Branch A Circularity & Non-Circular All-`n` Path Audit (`S1` vs `S4`):**  
   **Brutally honest verdict: Branch A currently has NO non-circular all-`n` proof bridge.**
   - `M44-A` killed `Phi_R2(eta)` and `Phi_flat(eta>0)`; `M45-B` killed standalone `S_1/S_2` MILP past `d=3`; `M46-A` showed `u_{I_n}` dominates Legendre `psi_n(beta)` at `beta <= 1.0` on `n=1,3,4,5,6` (and at high `beta`, `psi_n` locks onto product states `H_3 × H_3` with vanishing relative entangled gain: `0.15181 -> 0.01653 -> 0.04164 -> 0.00285`!).
   - Meanwhile, `M43-A`'s `T2-Ribet-1 A3` (`res/bnd in [0.063, 0.146]`) and `M41-B`'s `||p||_2^2 <= 7^{-2n/3}` hold on finite $n\le 5$ / `I_10..I_1120`, and Conv 10's `Thm T1-A1` proved slow $\varepsilon_n \to 0$ does **not** force $\hat\mu_\infty|_{B_0^k\setminus\{0\}} = 0$!
   - **Resource rebalancing recommendation:** Branch A has **not** been refuted (`Phi_Sh(eta)` at small $\eta$, `R_phi`, and `||p||_2^2 <= 7^{-2n/3}` all survive every test!), so keep it active — **but** `S4` (**$\Theta(Q_H) = \vartheta(Q_H)$ / $\Theta(Q_H^+) = \vartheta(Q_H^+)$** + non-periodic high-$d$ codes beyond `d=700`, `3.2588407547461085`) genuinely deserves **equal (50/50 or 40/40/20 with `S3`) priority**, because Branch B currently lacks an all-$n$ mechanism just as much as Branch A does!

3. **Highest-Leverage Moves 47–49 Plan (Zero-Matmul Except Labeled `[EXT-CONIC]`):**
   - **Move 47 (`T1-1`, `S2×S3`, `wick`):** Full real-reduced `B_3`-Wedderburn `Tracial-NPA_2` (`S29-A1.2`, NOT weaker `B49`!) on `C_7^3` (`L=317`) and `Cbar_7^3` (`[EXT-CONIC]`) → measure exact $r_{2\to 3}$ vs `3/7` and `2/7`! If both collapse, formally close fixed-$k$ `S2` (and `B49` as an asymptotic route).
   - **Move 48 (`T1-2`, `S3×S1`, zero-matmul `Rader-7` + `uint8`):** Exact `W(y) = I - F(y)` void-complement overlap + degree-4 `Gowers-U^3` cube-commutator defect + `S29-A3.2` $J_3$ balance across `C_5^2, C_5^4 KF, C_5^6 I_3(f), G_27` vs `I_10..I_12143` and `P_4/P_5` minimizers (`AST: 0` violations).
   - **Move 49 (`S4` parity balance, zero-matmul bitwise ILS/C99):** Rebalance onto **`(Q_H^+)^2` (`17 -> ?`, `2,401v`)** and **`Q_H^3` / `Q_H^+` × `C_7^2`** lower-bound/structure attack (testing whether `Theta(Q_H^+) = vt(Q_H)` is achievable, remembering one-way implication $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$!), paired with whatever survives Moves 47–48 (and zero `H_9^4`/`H_9^5`/`H_12^3` dual polish!).

---

## 5. Strict Hygiene Note
- Read-only everywhere except this memo (`01_T1_conv11_algebraic_audit.md`). `ShannonC7/`, `papers/`, `RESULTS.md`, and all prior campaigns untouched.
- Exact `alpha(Cbar_7^2) = 4` and all gap/margin ratios verified locally via single-threaded zero-matmul Python (`CUDA_VISIBLE_DEVICES=""`, `-B`).
