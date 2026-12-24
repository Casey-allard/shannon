# Convocation 5 — Chair T1 (Algebraic & Structural): All-$n$ Proof Architectures, `Q_H` Field-Independence, `S3` Negative Space & `Open Lemma T4-DenseV`

**Date:** 2026-12-23 · **Chair:** T1 (Algebraic, Structural, Quantum/Tracial & Quotient Geometry; 1 of 4 sequential)  
**Corridor (unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (gap `0.058826`, `1.773%`, log-gap `0.0178903522`). **Both `<` and `=` remain OPEN.**  
**Exact constant check (correcting Stage 39 `T4` typo):** $\bar\vartheta = 7/\vartheta(C_7) = 2.109916264175$, $F_0 = \vartheta(C_7)^2/7 = 7/\bar\vartheta^2 = 1.572416528431$, **`rho* = ln(F_0)/ln(vbar) = 0.606193906098`** (Stage 39 `T4` wrote `0.6063103647`), `c_vt = 2 + rho* = 2.606193906098`, `c_C23 = 2.545208462189`, `NL-1` edge-tolerance budget $\eta_{\max} = (1 - 2/c_\vartheta)\log_7 2 = 0.08285286$.

---

## 0. Anti-Loop & Banned-Mechanism Compliance

Zero banned mechanisms are proposed below: no `R_lin_avg`, no `R_phi`, no naive polymatroidal `TC(q_X)`, no finite `C_5^n[T_P]` sweeps, no `Q_H` linear `I+cA` or `F_2/F_3` rank-5 re-runs, no `exp206/211` lifts, no `deg1=0`, no `T1-C3-L`, no `T1-C3-U`, no `S_lt1` sweeps, no `q/|q|`, and no closed Bucket 1–50 families. Every claim carries an explicit status tag (`proved (Lean)`, `proved (written)`, `computer-assisted (exact)`, `numerical`, `refuted/closed`, `conjecture`).

---

## 1. Unvarnished First-Principles Evaluation of the Three Assigned Questions

### Q1 — `Q_H` `45v` `UNSAT` Upgrade, Field Extensions, Blowups `Q_H[Kbar_b]`, and Exact `Theta(C_7)` Scope

- **Strict One-Way Scope Boundary (`proved (written)`):** From verified co-homomorphisms $H_8 \le C_7 \le Q_H$ ($\alpha = 3, 3, 4$; $\vartheta = 3.301694, 3.317667, 5.216755$) and $\overline{K_7} \boxtimes Q_H \le C_7^{\boxtimes 3}$,
  $$\Theta(Q_H) = \vartheta(Q_H) \;\implies\; \Theta(C_7) = \vartheta(C_7),$$
  while the converse fails: **any** upper bound $\operatorname{minrk}_{\mathbb{F}}(Q_H) \le 5$ or $\mathcal{H}_f^{\mathbb{F}}(Q_H) < 5.216755$ kills **only** $\Theta(Q_H) = \vartheta(Q_H)$. It **cannot** bound $\Theta(C_7)$ below $\vartheta(C_7)$, because $\mathcal{H}_f^{\mathbb{F}}(Q_H) \ge \Theta(Q_H) \ge \sqrt{\alpha(Q_H^{\boxtimes 2})} = \sqrt{21} = 4.582576 > 3.317667$.
- **Exact Algebraic Identities Newly Checked on $Q_H = C_7^{\boxtimes 3}/\langle(1,2,3)\rangle$ (`computer-assisted (exact)`, 0.1 s Python):**
  - Quotient coordinates $(x, y) = (a + 2c, b + 4c) \pmod 7$ give $|S_{26}| = 26$, and **`dir (1, 6)` has `6/6` nonzero multiples in $S_{26}$**, so the $7$ parallel lines $\{(t+k, 6k) : k \in \mathbb{F}_7\}$ partition $Q_H$ into $7$ disjoint $K_7$ cliques: **$\overline{\chi}(Q_H) \le 7$** (note `line <(1,1)>` in `move11a`'s basis maps to `dir (1,6)` here). No $K_8$ extends that line (`ext = []`).
  - Exact fractional clique cover matches the cubed fractional Haemers bound of $C_7$:
    $$\overline{\chi}_f(Q_H) \;=\; \frac{49}{8} \;=\; 6.125 \;=\; \frac{(7/2)^3}{7} \;=\; \frac{\mathcal{H}_f^{\mathbb{F}}(C_7)^3}{7}.$$
  - Stabilizer $|\operatorname{Stab}_{\mathrm{GL}_2(\mathbb{F}_7)}(S_{26})| = 6 \cong S_3$ (induced by permuting + negating the three quotient coordinates $(a,b,c)$ modulo $(1,2,3)$).
  - Galois conjugates of $\vartheta(Q_H) = \vartheta_1^3/7$: $k=1 \mapsto 5.216755$, $k=2 \mapsto 2.775463$, $k=3 \mapsto 0.295488$ ($Q_H$ is **not** Galois-silent).
  - Fractional blowup thresholds $Q_H[\overline{K_b}]$ required to drop below $\vartheta(Q_H) = 5.216755$ (vs. $\overline{\chi}_f = 6.125$): `b=1: rk<=5` (`5.000`), `b=2: rk<=10` (`5.000`), `b=3: rk<=15` (`5.000`), `b=4: rk<=20` (`5.000`), `b=5: rk<=26` (`5.200`), `b=6: rk<=31` (`5.167`), `b=7: rk<=36` (`5.143`).
- **Can Move 11a's `45v UNSAT` (`F_2, F_3`) be upgraded field-independently?** **Yes — Architecture 2 below.** Because $\alpha(Q_H) = 4$ and target rank $r = 5$, the deficit is **$d = r - \alpha = 1$**, identical in form to Cycle 8 `Thm A8.2` on $C_7^{\boxtimes 2}$ ($I_{10}$, $r = 11$, $d = 1$). On $Q_H$'s `I_4 = [0, 2, 15, 28]` (`na_hist = (4, 15, 17, 9, 4)`, i.e. `41` vertices outside $I_4$ having $\ge 1$ non-adjacency to $I_4$, `9` in `na_3`, `17` in `na_2`, `15` in `na_1`), our exact check found **`216` ordered empty-common-neighbor non-edge pairs (`u_x z_y = 0`)** (`146` already in `30v`, `18` inside `na_3`) and **`322` one-term binomial equations** ($\tilde u_{x,i}\tilde v_{y,i} + u_x z_y = 0$). Cycle 8 solved $C_7^{\boxtimes 2}$'s `102` zero-pairs via `42` maximal compatible bicliques (`29` universal-prop + `13` $\mathbb{Q}$-Gröbner `[1]`). **Even if successful, that only proves `1`-copy $\operatorname{minrk}_{\mathbb{F}}(Q_H) \ge 6$** (not $\mathcal{H}_f^{\mathbb{F}}(Q_H) > 5.2168$, and not $\Theta(C_7) < \vartheta(C_7)$).

### Q2 — Global Non-PSD / Non-Positive-Map / Non-Submodular Vrana Spectral Point (`S3`)

- **Honest verdict (`refuted/closed` for all currently constructible finite-family classes):** The intersection of Buckets 16 (all submodular dimension ranks $\ge 3.5$), 38 (every `CP <= K <= S_+` and `S_+ <= K` sandwich), 39 (every finite positive-map cone factors as $\phi_{\mathcal{P};D,W} = c\cdot\vartheta$), 47 (clique-space `W` duals), Stage 29 `Thms S29-A2.1–A2.3` (Schatten-$L^p(\tau)$, op-norm, $k\ge 3$ vanishing non-multiplicativity), Stage 40 `Thms M2-1–M2-6` (BJ $\ell_p$, pairwise $\ell_p$, $s=3$ crossing sums, tropical ranks, 1-copy 4-tensor `pr >= 4`), `F13-C2` (derived fitting systems $= 7/2$), and the Host-Graph Impossibility Lemma (`C_7^d <= H^m` into any fractional-Haemers host $\mathcal{H}_f(H) < \vartheta(H)$ is locked $\ge 3.5$) **leaves zero currently constructible finite-family multiplicative Vrana spectral point inside `[3.258841, 3.317667)`**.
- **Sole unsealed convex/tracial escape regime (`F14-C1`, `conjecture`):** Growing-degree tracial SOS gap profile (`pan-math-synthesis/wave1/LEDGER.md` §`F14-C1`, Stage 35 `H4`, Stage 38 Door 6b):
  $$T_d^{\mathrm{tr}}(G) := \inf\Bigl\{M \in \mathbb{R} : M\cdot 1 - \sum_v X_v = \sum_j A_j^* A_j + \sum_\ell [B_\ell, C_\ell] \bmod I_G,\; \mathrm{len}(A_j, B_\ell, C_\ell) \le d\Bigr\},$$
  $$D_n(\varepsilon) := \min\bigl\{d \ge 1 : T_d^{\mathrm{tr}}(C_7^{\boxtimes n}) \le (\vartheta(C_7) - \varepsilon)^n\bigr\}.$$
  Note explicitly: $T_d^{\mathrm{tr}}$ is **not** a multiplicative Vrana spectral point (`S3`); it bypasses Bucket 39 and fixed-level `Tracial-NPA_k` $\boxtimes$-supermultiplicativity strictly by letting word length $d = d(n) \to \infty$ (with the abelianization floor $T_d^{\mathrm{tr}}(G) \ge \mathrm{Las}_d(G)$). Its **single missing lemma / falsifier** is $\alpha_{\mathrm{tr}}(C_7^{\boxtimes n_0}) \ge \vartheta(C_7)^{n_0}$ (which would refute all $\varepsilon > 0$ and prove $\Theta_{\mathrm{tr}} \ge \vartheta$) vs. exhibiting $D_n(\varepsilon) = O(n)$ (which proves $\Theta(C_7) \le \vartheta - \varepsilon$). No finite-$n$ computation can decide $D_n(\varepsilon)$; I do **not** propose a disguised finite-level `S3` tweak.

### Q3 — All-$n$ Algebraic Code Architectures (`S4`: $C_7^{\boxtimes n}$, $Q_H^{\boxtimes n}$, $P^*$)

- **Two hard structural reductions (`proved (written)` / `refuted/closed`):**
  1. **`Q_H`-linear codes sit strictly inside $\Theta_{\mathrm{lin}}(C_7)$:** Because $Q_H = C_7^{\boxtimes 3}/\langle(1,2,3)\rangle$ is a linear quotient, any $\mathbb{F}_7$-linear independent subspace of $(\mathbb{F}_7^2)^m = \mathbb{F}_7^{2m}$ of dimension $k$ avoiding $S_{26}^m$ lifts to a linear code of dimension $k+m$ in $C_7^{\boxtimes 3m}$ with rate $7^{(1+k/m)/3}$. Beating `C23` (`3.258841`) requires $k/m > 0.821315$ (equivalently $n/r = 3/(2 - k/m) > 2.545208$, vs. $\vartheta$: $k/m = 0.848896$). Therefore algebraic codes inside $Q_H^{\boxtimes m}$ **inherit** `Thm D8-5` (`1,980` constacyclic kills) and `Thm D8-6`'s Ternary Poisson-Cancellation Law (`-99.957%` negative phase coherence at `[23,14]_7`; `-99.991%` at `[28,17]_7`).
  2. **Classical Weil-equidistributed families are closed (`Thm D8-6`):** AG Goppa / Hermitian / Trace-GRS / BCH / Frobenius / explicit $C_{28}$ (`0/3,030` hits) all produce `~0` net cancellation (`~1,000` bad pairs vs. `1,166` random at `[23,14]_7`). Likewise `Move 11b` closed $C_5[q]^2$ at $\vartheta_3^{S_3} = \alpha_w$ across all 5 weights (including `P* = 134,753`).
- **Exact consequence:** Any all-$n$ algebraic construction beating `C23` inside $\Theta_{\mathrm{lin}}(C_7)$ **must** be strongly non-pseudorandom with Lee-phase bias persisting as $n \to \infty$ — and the **exact mathematical object** sitting right on the boundary of *both* the linear upper bound and the linear lower bound is **`M = M_{H_5}^{\oplus t} + U V^\top` with small rank $s < 0.0993\, r$ and dense $V$ (`t_0 = 0`)** (`Open Lemma T4-DenseV`). Architecture 1 attacks it head-on.

---

## 2. Dual Prior-Art Lookup Log (Run Before Formulating Both Architectures)

| Query Tool & Exact String | Key Hits Returned (Diagnostic Recall) |
|---|---|
| `atlas_query.py --search "haemers"` | 15 buckets (`Bucket 02, 04, 06, 08, 11, 14, 16, 23, ...`), 0 open seams — `Bucket 16` (`H_f^F(C_7) = 7/2`). |
| `atlas_query.py --search "groebner"` | `0 bucket(s), 0 open seam(s)`. |
| `atlas_query.py --search "linear"` | 6 buckets (`Bucket 20, 26, 36, 39, 45, 47`), 0 open seams. |
| `atlas_query.py --search "submodular"` | `Bucket 16` + open seam **`S3`**. |
| `atlas_query.py --search "tracial"` | `Bucket 49` + open seams `S1, S2, ...`. |
| `atlas_query.py --search "asymptotic"` | 5 buckets (`Bucket 36, 37, 43, 47, ...`), 3 open seams. |
| `archive_search.py "(DenseV OR multi-coset OR T4-BUT OR sparse-column) AND (Bochner OR linear OR M_H5)" --all` | 8 hits: `stage39/.../T4_THETA_LIN_RANK_STABILITY_AND_OMEGA.md` (`Thm T4-BUT`, `T4-5`, `T4-6`, `Open Lemma T4-DenseV`), `stage39/STAGE39_REPORT.md` §3, `stage40/.../00_HISTORY_CHECK_STAGE40.md` §4.2 (confirming `T4-DenseV` was named as a roadmap item and **remains unclosed**!). |
| `archive_search.py "(Q_H OR blowup) AND (Nullstellensatz OR groebner OR F_4 OR F_9 OR fractional)" --all` | 8 hits: `cycle8/algebra/verify_cycle8_algebra.py` (`nullstellensatz_proof_core_W`), `cycle9`, `cycle16`, `strike3a_undirected_g26_cert.py`. |
| `archive_search.py "Q_H AND (blowup OR fractional OR chi_f OR Kbar OR 6.125)" --all` | 8 hits: `cycle15/algebra/verify_cycle15_algebra.py` (`C_7^2[Kbar_2]` only), `cycle27/banach`; **zero** prior hits on `Q_H[Kbar_b]` or `Q_H` `d=1` Gröbner. |
| `archive_search.py "(F14-C1 OR growing-degree) AND tracial" --all` | 8 hits incl. `pan-math-synthesis/wave1/LEDGER.md` §`F14-C1`, `D6_COUPLED_IDEMPOTENCE_AND_THETA_N_PSATZ.md`, `15_stages39-41.md` (`rho*` erratum!). |

---

## 3. Flagship All-$n$ Architecture 1 (`Theta_lin(C_7) < vartheta(C_7)` + Dual-Purpose `S4` Lower Test) — Slice-Coupled `lam`-Shift Multi-Coset Bochner Architecture for `Open Lemma T4-DenseV`

**Closed Bucket(s) & Assumption(s) Broken (1 sentence):** This architecture breaks Stage 39 `Thm T4-5`'s single-`eta=0` scalar Poisson collapse ($7^s F_0^r$) and Stage 38 `Thm D8-3`'s standalone $\mathcal{E}_2$-based confusion between the unshifted $\lambda = 0$ collision slice and actual shifted-slice hole coverage $\Sigma(M) = \bigcup_{\lambda \in \mathbb{F}_7^s} (U\lambda + \Sigma_\lambda(M_0))$, while extending `Thm T4-BUT` beyond clean-column blocks ($t_0 = 0$).

### 3.1 Exact Theorem Schema & Lemma Chain

**Target Theorem (`Theta_lin(C_7) < vartheta(C_7)` across 100% of $\Delta_2$, `conjecture`):** There exists $\varepsilon > 0$ such that for every $r \ge 1$ and every edge-free $M \in \mathrm{GL}_r(\mathbb{F}_7)$,
$$\bar\vartheta^{m_3(M)} \;\le\; \vartheta'\!\bigl(G(M)\bigr) \;\le\; (F_0 - \varepsilon)^r, \qquad F_0 = \frac{7}{\bar\vartheta^2} = 1.5724165284.$$
*(Scope note — `proved (written)` via Stage 32 `Thm 32-2.A` and `Thm D8-3(3)`: this unconditionally settles $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ and `NL-1` codes with edge budget $\eta < 0.082853$, **not** unrestricted nonlinear $\Theta(C_7)$!)*

- **Lemma 1 (Verified — `Thm D8-3` + `Thm T4-1` + `Thm T4-2` + `Thm T4-BUT`):**
  1. Quasirandom regime ($\mathcal{E}_{14}(M) \le 0.19^r$) is killed at $k = 7$ since $(7/9)^7 = 0.172182 < 0.202031 < 0.217463$.
  2. Column-sparse regime ($M = M_0 + \Delta$ with $t_0 \ge \delta t$ clean $2\times 2$ column-blocks) obeys $\vartheta(G(M)) \le (F_0 \cdot 0.923772^\delta)^r$ for arbitrary $\Delta$-rows and rank up to $(1-\delta)r$.
- **Lemma 2 (Exact Preliminary Falsification We Just Executed — `computer-assisted (exact)`, 0.5 s Python):** Splitting $Z(M) = Z_0 \sqcup Z_1$ with $Z_0 = Z(M)\cap Z(M_0)$ and $Z_1 = Z(M)\cap \Sigma(M_0)$ against bare $\Psi_{M_0}$ yields the **exact** Parseval inequality
  $$\widehat{g_3}(0) \;\le\; \bar\vartheta^t\!\left(1 + \sum_{z \in Z_1} \Psi_{M_0}(z)\, g_3(z)\right),$$
  **but bare $\Psi_{M_0}$ alone FAILS on dense rank-1 shears** $M = M_{H_5}^{\oplus 2} + uv^\top$ (`12/12` random dense edge-free shears at $r=4$): `|Z(M)|` collapses from `720` to `44..176` (`old = 14..52`, `new = 24..124`), yet **`max_{Z_1} Psi_{M_0}` hits `1.0000`** (`#1, #10`) and $\bar\vartheta^2(1 + \sum_{Z_1}\Psi_{M_0}) \in [18.396, 159.530] \gg F_0^4 = 6.113$. Why? Because $\Psi_{M_{H_5}}(z_1, z_2) = \psi(z_1)$ is completely blind to $z_2, z_4$, so any working dual **must** couple $\Psi_{M_0}$ to $(U, V)$!
- **Lemma 3 (New — Exact `lam`-Slice Decomposition Explaining the $\mathcal{E}_2$ vs. $|Z(M)|$ Paradox, `proved (written)`):** For any $M = M_0 + U V^\top$ ($\operatorname{rk}(UV^\top) = s$),
  $$N_M(z) \;=\; \sum_{\lambda \in \mathbb{F}_7^s} N_{M_0, \lambda}(z - U\lambda), \qquad N_{M_0, \lambda}(w) := \#\{(a,b) \in T_1^r \times T_1^r : a + M_0 b = w,\; V^\top b = \lambda\}.$$
  Hence:
  1. Why `Lemma S39-R` forces $\mathcal{E}_2(M) \ge 7^{-s}(1+\mathcal{E}_2(M_0)) - 1 \to \infty$ for $r \ge 22, s < 0.0993\,r$: that variance spike comes purely from the **single unshifted $\lambda = 0$ slice** $N_{M_0, 0}(z)$.
  2. Yet the **actual hole set** is the **intersection** of all $7^s$ shifted complements:
     $$Z(M) \;=\; \bigcap_{\lambda \in \mathbb{F}_7^s} \bigl(\mathbb{F}_7^r \setminus (U\lambda + \Sigma_\lambda(M_0))\bigr).$$
     For any $\lambda \ne 0$, the shift $U\lambda$ floods $\Sigma_\lambda(M_0)$ directly into $Z(M_0)$ on every block $j$ where $(U\lambda)_{2j-1} \ne 0$ (which is why $|Z(M)|/7^r$ crashes $16\times$ at $r=4$ and $22\times$ at $r=6$!).
- **Lemma 4 (Weakest Lemma — Exact Dual Target, `conjecture`):** Construct a $(U, V)$-coupled Bochner-positive dual $W(z)$ (generalizing `Thm T4-BUT` from $t_0 \ge \delta t$ to $t_0 = 0$) satisfying $W(0) \le 1$, $W|_{Z(M)} \le 0$, $\widehat{W} \ge 0$, and $\widehat{W}(0) \ge 7^r (F_0 - \varepsilon)^{-r}$, **OR** prove the hole-slice upper bound
  $$\mathbb{P}_z\!\bigl(\forall \lambda \in \mathbb{F}_7^s,\; N_{M_0,\lambda}(z - U\lambda) = 0\bigr) \;\le\; \rho^r, \qquad \rho < 0.202031$$
  for every dense-$V$ edge-free $M = M_{H_5}^{\oplus t} + U V^\top$ with $0 < s < 0.0993\,r$ (note: for `r=4` sample `#2`, `|Z|/7^4 = 0.0183 < 0.2020^4`? No, $0.2020^4 = 0.00166$, so **raw hole count** still needs $\mathcal{E}_{2k}$ or **$\vartheta'(G(M))$-dual**!). **Explicitly check the win-win flip:** if instead some dense rank-$s$ shear $M = M_{H_5}^{\oplus t} + U V^\top$ **violates** the `H_5` ceiling (`m_3(M) > t` with `n/r > 2.5452`), it immediately constructs a non-pseudorandom Lee-phase-biased linear code beating `C23`!

### 3.2 Exact `< 60 s` Local Weakest-Lemma Falsifier (`N <= 343`, `< 80 MB` RAM)
- **Target:** Test the `lam`-slice conditional **variance / moment** $\mathcal{E}_2^{(\lambda \ne 0)}(M) := \text{excess of } N_M^{\mathrm{shifted}}(z) = \sum_{\lambda \ne 0} N_{M_0,\lambda}(z - U\lambda)$ **and** exact dual support anatomy of optimal $\Psi_M$ from HiGHS LP (`G(M)` on `r=4`, `7^4 = 2401` sparse/dense LP — or `r=3, 7^3 = 343` dense matrix!) on the `12` dense rank-1 shears `#0..#11` above:
  - Inspect whether optimal Schrijver dual $\Psi_M$ on `#0..#11` factors via a `7`-coset sum $\sum_{\lambda \in \mathbb{F}_7} \alpha_\lambda(\cdot) \Psi_{M_0}(\cdot - U\lambda)$ (zero-cost test: check feasibility of $\sum_{\lambda} c_\lambda \Psi_{M_0}(z - U\lambda) \le 0$ on $Z(M)$ with $\widehat{c} \ge 0$!).
  - **Falsifier criterion:** If $\min_{M \in \text{dense } r=4} \vartheta'(G(M)) / \bar\vartheta^2 \to 1$ only on `lam = 0`, `lam`-shift dual works; if the optimal $\Psi_M$ has essential support strictly outside $\operatorname{span}\{\Psi_{M_0}(\cdot - U\lambda)\}$, test whether `M = M_{H_5}^{\oplus 2} + u v^\top` (rank-1) or `r=6, t=3` dense rank-1 shears (`t_0 = 0`) yield **any** hole-graph clique of size $\ge 5$ (`r=4`: $m_3 \ge 3$ gives $R = 7^{1-4/11} = 3.2591 > \text{C23}$! `r=6`: $m_3 \ge 4$ beats $H_5$!).
- **Calibration Quartet Check:**
  - `C_5`: $M = [2] \in \mathrm{GL}_1(\mathbb{F}_5)$ has $Z([2]) = \emptyset$, $m_3 = 0$, $F_0(C_5) = 1.0$, saturating $\Theta(C_5) = \sqrt{5}$ with zero slack (`Gate G1` PASS).
  - `C_7bar`: $n < 2r$ (trivially exact).
  - `W32.3`, `C_5^4`, `G_27`, `P_6 = 3`, `H_8 = 3.301694`: N/A as a multiplicative graph spectral point (strictly a $\Theta_{\mathrm{lin}}(C_7)$ / `NL-1` upper-bound architecture).

---

## 4. Architecture 2 (`Q_H`-Only Structural Theorem — NOT a $\Theta(C_7)$ Bound) — Field-Independent `d = 1` Schur-Complement Biclique & $\mathbb{Q}$-Gröbner `[1]` Proof for $\operatorname{minrk}_{\mathbb{F}}(Q_H) \ge 6$ (+ $Q_H[\overline{K_2}]$ Check)

**Closed Bucket(s) & Assumption(s) Broken (1 sentence):** This architecture breaks Move 11a's prime-field-only restriction ($\mathbb{F}_2, \mathbb{F}_3$ backtracking) by lifting the `d = 1` Schur-complement decomposition (Cycle 8 `Thm A8.2`) from $C_7^{\boxtimes 2}$ to $Q_H$'s `41`-vertex core (`216` zero-pairs, `322` one-term binomials), certifying characteristic `0` and all but finitely many explicit primes simultaneously.

### 4.1 Exact Theorem Schema & Lemma Chain
- **Target Theorem (`Q_H`-only, `conjecture`):** $\operatorname{minrk}_{\mathbb{F}}(Q_H) \ge 6$ for $\mathbb{F} \in \{\mathbb{Q}, \mathbb{R}, \mathbb{C}\}$ and for all finite fields $\mathbb{F}_q$ except at most an explicit finite set of bad characteristics $P_{\mathrm{exc}}$ (containing no prime $\in \{2, 3\}$ by Move 11a).
- **Lemma 1 (Exact Schur-Complement Reduction, `proved (written)`):** Pin $I_4 = [0, 2, 15, 28]$ in $Q_H$ ($M_{I_4, I_4} = I_4$). By $\mathrm{GL}_5(\mathbb{F})$ gauge fixing, any rank-$5$ ($d = 1$) fitting matrix of $Q_H$ exists over $\mathbb{F}$ iff there exist $\tilde u_{x,i}, \tilde v_{y,i}, u_x, z_y \in \mathbb{F}$ on the `41`-vertex core $W_{41} = \{v \notin I_4 : |N^c(v)\cap I_4| \ge 1\}$ satisfying
  $$\sum_{i \in N(x)\cap N(y)\cap I_4} \tilde u_{x,i}\tilde v_{y,i} + u_x z_y \;=\; \delta_{x,y} \qquad \forall\, x, y \in W_{41} \text{ with } x = y \text{ or } xy \notin E(Q_H).$$
- **Lemma 2 (Zero-Pair Biclique Decomposition, `computer-assisted (exact)` inputs already verified):** On $W_{41}$, the **`216`** ordered non-edge pairs $(x, y)$ with $N(x)\cap N(y)\cap I_4 = \emptyset$ enforce $u_x z_y = 0$, restricting the support $(U_+, Z_+)$ to maximal compatible bicliques (note `18` lie strictly inside `na_3`, where every diagonal also satisfies a **single-term** binomial $\tilde u_{x,i_x}\tilde v_{x,i_x} + u_x z_x = 1$).
- **Lemma 3 (Weakest Lemma — Biclique Explosion Risk & Elimination Denominators, `conjecture`):** Each maximal compatible biclique must be refuted by either (a) field-universal $k \le 4$ propagation (zero-pivots + invertible subblocks), or (b) `sympy.groebner(..., domain=QQ) == [1]` (Hilbert Weak Nullstellensatz over $\mathbb{Q}, \mathbb{R}, \mathbb{C}$, recording all prime divisors of pivot denominators to form $P_{\mathrm{exc}}$). Note **explicit honest limit:** even if all bicliques return `[1]`, this leaves **fractional Haemers** $\mathcal{H}_f^{\mathbb{F}}(Q_H) \in [\sqrt{21} = 4.582576, 6.125]$ open (starting with `Q_H[Kbar_2]` at `rk <= 10`, `98 x 98`!) and **does not** move the $\Theta(C_7)$ corridor.

### 4.2 Exact `< 60 s` Local Weakest-Lemma Falsifier (`N = 49`, `< 40 MB` RAM)
- Enumerate the maximal compatible bicliques of the `216` zero-pairs on $W_{41}$ (and its smaller `30v` subset with `146` zero-pairs, plus `na_3` `18` zero-pairs) and apply field-universal propagation.
  - **PASS / Promote to `wick`:** If `<= 500` bicliques survive universal propagation (or `Q`-Gröbner closes them in `< 60 s`), we immediately obtain a **field-universal** `minrk_F(Q_H) >= 6` theorem!
  - **Falsifier / Pivot:** If the biclique count explodes exponentially on $W_{41}$, first test the `S_3`-orbit-reduced `4-IS` core (smaller `P_exc` / `I_4` sym-breaking) — or pivot directly to testing `minrk_{F_5}(Q_H) <= 5` (`45v`) on `wick` and `Q_H[Kbar_2]` (`rk <= 10`) over `F_2` / `R`.
- **Calibration Control:** On $C_5^{\boxtimes 2}$ ($r = 7$, $d = 2$) and $C_7^{\boxtimes 2}$ (`13v` core $W$, $I_{10}$, $r = 11$, $d = 1$), Cycle 8's exact pipeline already reproduces `42` bicliques (`29` universal + `13` $\mathbb{Q}$-Gröbner `[1]`). On $G_{27}$ (`F_2, r = 7`), the solver **must** return `SAT` (no false kill).

---

## 5. Summary of Exact Next Actions Recommended for Convocation 5 Synthesis

1. **Prioritize Architecture 1 (`Open Lemma T4-DenseV`)** as the highest-leverage all-$n$ algebraic/analytic theorem target: test the `lam`-shift dual feasibility `sum_lam c_lam Psi_{M_0}(z - U lam) <= 0` on `Z(M)` AND `r=4` / `r=6` dense rank-1 clique search (`m_3 >= 3` at `r=4` would already beat `C23`!). Note: even a full proof closes $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ + `NL-1` ($\eta < 0.0829$), **not** unrestricted $\Theta(C_7)$.
2. **Run Architecture 2's `< 60 s` biclique-count probe on `Q_H`'s `216` zero-pairs** strictly as a cheap, clean `Q_H`-only theorem check (never conflating `Q_H` with $\Theta(C_7)$!).
3. **Keep `F14-C1` (`T_{d(n)}^{tr}` / $\alpha_{\mathrm{tr}}(C_7^{\boxtimes n_0}) \ge \vartheta^{n_0}$) flagged honestly** as the sole unsealed convex/tracial escape regime outside Buckets 16 + 38 + 39 — acknowledging that no finite-family multiplicative `S3` spectral point is currently constructible.
