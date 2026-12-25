# Convocation 12 — Final Synthesis Blueprint: All-$n$ Proof-by-Contradiction Architecture (`Post-Move 49`)

_Chair: **A2 — Chief Synthesis Architect** · Date: 2026-12-25 · Anchor: `origin/main` `486daa4d8` (post-Move 49)_  
_Corridor (unchanged — **both `<` and `=` remain open**; Convocation 12 claims **zero** corridor movement):_  
`3.258840066218353` (Lean 4, `ShannonC7/Main.lean`, `74` files, `20,010` thms, `0 sorry`) $\le$ `3.2588407547461085` (`d=700` `C23`; ext `3.258840854198368...`, not re-audited) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`vt(Cbar_7) = 2.1099162641747427`, `F_0 = 1.5724165...`, `u_1 = 1/(2 cos(pi/7)) = 0.554958132`, log-gap `0.0178903522`).  
_Audit authority: Enforces **all 7 mandatory overrides** from Chair `A1` ([`05_A1_conv12_redteam_audit.md`](05_A1_conv12_redteam_audit.md) §4). Every numerical receipt is quoted verbatim from [`checks/a1_conv12_probes.json`](../checks/a1_conv12_probes.json) or Round-1 memos (`T1–T4`)._  
_Write scope: This file ONLY. Zero other files modified._

---

## 1. Executive Answer to the User's Mandate

Convocation 12 asked for a concrete **all-$n$ proof by contradiction** ($\Theta(C_7) = \vartheta(C_7) \implies \text{False}$) integrating everything verified through Move 49. **Adversarial audit cuts cleanly through wishful shortcuts and leaves one exact, proved, non-conic backbone paired with one crystal-clear open lemma:**

1. **Both naive Route II (`W_B0_frac -> 0`) and `M-T4-2`'s `>= 80%` `w_2/n >= 0.564` empirical premise are `KILLED`.**
   - On $C_7$, the exact multiplier ratio $\rho_7(k)/2 = \frac{1+\cos(2\pi k/7)}{1+2u_1\cos(2\pi k/7)}$ equals **`1.032481 > 1`** at $k = \pm 2$ (vs `C_5: [0.894427, 0.947214]`, `C_6: [1.0, 1.0]`). Under $\Theta(C_7) = \vartheta(C_7)$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ and $\varepsilon_n n \to \infty$ (e.g. $\varepsilon_n = n^{-1/2}$), `1 - |I_n|/vt_7^n -> 1`, the exact `W_B0_frac` sandwich widens to **`[0.068849, 4.940315]`** (`n=50`) and **`[0.004747, 24.444257]`** (`n=100`), product codes decay exponentially to `0` (`T3-1`), and the `C_5^{2k}×{0,2}^{\lfloor\sqrt{n}\rfloor}` counterexample drives raw `W_B0_frac -> 0` while approaching $\vartheta(C_5)$.
   - Directly measured by `A1`, only **`10.31%` (`I_10`), `31.43%` (`I_33`), `22.27%` (`I_108`), and `47.19%` (`I_367`)** of `E_{B_0}(S_n)` sits at `w_2/n >= 0.564` (vs `randMIS`: `27.83%` on `C_7^2`, `27.80%` on `C_7^3`), killing `M-T4-2`'s `>= 80%` hypothesis.
2. **The surviving all-$n$ proof-by-contradiction backbone is `M-T4-1a` (Anisotropic Multi-Affine Log-Concavity Staircase on $[u_1, 1]^n$), strictly strengthened by `T1-RI` / `T2`'s `C_1^{opt}` and `T3`'s transition-width metric `kappa_n`.**
   - `M-T4-1a` is **`SURVIVES (proved)`** in 4 lines, **completely eliminates the unproved `C_1 >= 0` and `G2` obligations** of isotropic Route I, handles kinks unconditionally, is immune to `T4-KILL-1` (random-set energy blowup **`1.004779^k`** at `s_0=0.56`, **`1.023737^k`** at `0.58`, **`1.042695^k`** at `0.60`, **`1.421857^k`** at `1.00`), and passes every true $p=1$ `C_5` control (`KF_chiral`, `I_3^{ch}(f)`) with zero false separation.
   - **Honest gap:** Even with `M-T4-1a` proved, assuming $\Theta(C_7) = \vartheta(C_7)$ is *still* satisfied by any non-periodic near-code family $I_n$ with $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$). The entire `<` proof therefore collapses to **one crisp non-conic open lemma (`Open Lemma T4-1`, or equivalently isotropic `Open Lemma T1-RI-Width`)**: prove a uniform-in-$n$ proportional-tail edge-activity floor $\liminf_n \frac{1}{n}\sum_{k=\lceil\theta_0 n\rceil}^n \bar{\mu}_{n, k}(s_0) \ge c > 0$ (or transition-width floor $s_{1/2}(n) - u_1 \ge \delta > 0$) at some fixed $s_0 \in (u_1, 0.58]$ — **not** at `s_0 = 0.60` alone, where `C_7^5` already collapsed to `Delta_5 = 0.0445, Lambda_5 = 0.0549` and `C23` caps average $\Lambda$ on `[u_1, 0.60]` at **`0.229255`**.
3. **Executable next step (Move 50):** **One unified, strictly zero-matmul (`AST = 0`) `wick` 32c CPU falsifier** fixing all 6 suboptimal/saddle rows in `m49b`, testing `M-T4-1` + `C_1^{opt}` + `kappa_n` across `C_7^{2..8}` (true `I_108`, `I_3686`, `I_12143`) on `s in [0.557, 0.62]`, running exact 5-graph calibration, and closing `49A`'s `d=7,8` `loc_sadd_cond` null confound plus `Chunk 23` (`I_1118` vs `I_1120`) / `E_{B_0}/eta_n` / `P_1(y)` / `ext_1` diagnostics. **Defer Move 48A's 32c ADMM `d=3` `Tracial-NPA_2` build** and **pivot `S4` off fixed-$H$-fibered `Q_H^+` coset-lifting onto `S4-PIVOT-1`**.

### Reconciled 22-Row Verdict Tally (`A1` §2 — Exact Match)

| Verdict Category | Count | Enumerated Claim IDs (`A1` §2 Table) |
| :--- | ---: | :--- |
| **`SURVIVES (proved)`** | **`8`** | `#1` `M-T4-1a` 4-line staircase · `#3` `M-T4-2` exact `rho_q/2`, `tau_*`, dual-scale, `E_sb[m_L]` · `#6` `W_B0_frac` sandwich & `KF_ch` `20v` jump · `#7` `T3-1` product decay & `C_5^{2k}×{0,2}^{m_n}` · `#12` `m49b` `C_7^4` `I_10^2` + 5 missed products + `C23` caps · `#14` `exp206` `Y_1` $\mathcal{C}_1$ single-`±3` shell · `#16` `Q_H^+` `r_const=1.76676`, `Za_B0`, anisotropic `Cbar_7` · `#20` `s_c=1.0` exact conflict polys & `a=1` witnesses |
| **`SURVIVES`** | **`5`** | `#2` `M-T4-1` all-$n$ reduction via `Open Lemma T4-1` · `#9` `T3` Galois conjugates, `u_1+u_1^2<1`, `loc_sadd_cond` SE audit · `#10` `M50-T3-TRANSITION-WIDTH` & `S4-PIVOT-1/2` · `#11` `C_1^{opt}` Schur surrogate (`+V_h=0` guard) · `#17` Defer 48A 32c ADMM `d=3` `Tracial-NPA_2` |
| **`WOUNDED`** | **`7`** | `#5` `T4` `ext_1` mismatch (`4,4,6,7`, not `5,3,4,8`) · `#8` `T3` `alpha` inversion bias (ignored `r_1/r_0`) · `#13` `T2-C12-1` `m_n^{qc}(s)` (still fixed-$k$ `S29-A1.5`, `[EXT-CONIC]`) · `#15` `T1` `C_7^1 G_1` mixed `k=3` vs `k=vt_7` · `#18` `T1-RII` `Chunk 23` quantifier barrier & `M1118` vs `M1120` · `#19` `T1-RIII-A/B` (`T_s` KL decay `0.474^n`, no closed-form `psi_n`) · `#22` `"51 closed"` count (actually `49 + B49 + B50`) |
| **`KILLED`** | **`2`** | `#4` `M-T4-2` `>= 80%` `w_2/n >= 0.564` empirical premise · `#21` Naive Route II (`W_B0_frac -> 0` under `Theta = vartheta`) |
| **Total** | **`22`** | **`8 + 5 + 7 + 2 = 22`** |

### Mandatory Factual Errata Recorded (`A1` §4.6 + Audit)

1. **`docs/OBSTRUCTION_MATRIX.json` exact status count:** `51` total entries = **`49` `closed`** + **`1` `positive-finite-d`** (`Bucket 49`) + **`1` `closed-duplicate-diagnostic`** (`Bucket 50`), plus `6` open seams (`S1–S6`). Do **not** cite `"51 closed"`.
2. **`T1` `C_7^1` `G_1` matrix mismatch:** `t24 = 0.153989, t25 = 0.192021` correspond to **`k = 3`** (`det_even_k3 = +0.059138, det_odd_k3 = 0.000000`), whereas `det_even_vt = +0.051073, det_odd_vt = -0.026852, odd_min_eig_vt = -0.081696` require **`k = vt_7`** (`t24_vt = 0.202907, t25_vt = 0.253020`). With the corrected `k = vt_7` entries and odd-block off-diagonal sign `-t24`, `odd_eigvec_B0_power_share = 0.998915` (`99.891%`) holds exactly.
3. **`s_c = 1.000000` on `I_3686` and `I_12143` is a finite-$n$ private-neighbor artifact, NOT a capacity obstruction:** Exact conflict-weight polynomials match `m49b_out.json` to `<= 1.11e-16`: `I_3686` gives `min(s^4+s^5, s^3)` (crossing at `phi^{-1} = 0.618034`, `0.56: 0.153418`, NOT `0.1533`), `I_12143` gives `min(2s^5+s^6, s^4+s^5, s^1)` (`0.56: 0.140987`), and direct seed checks confirm explicit **`a = 1` private-neighbor vertices**: **`[0,0,0,0,4,3,0]`** (`d7_M3686.txt`) and **`[0,3,6,1,1,1,2,5]`** (`d8_M12143.txt`). Exact `ext_1` counts on repo `I_1..I_5` are **`2, 4, 4, 6, 7`** (`I_5`: `a=1:3, a=2:4`; NOT `T4`'s `5, 3, 4, 8`). Meanwhile `C_5^{2k}×{0,2}^{m_n}` has `s_c = 1.000000` for *all* $n$ despite $\alpha_n^{1/n} \to \vartheta(C_5)$.
4. **Additional audit hygiene:** (a) **`Chunk 23` used `C_7^6_M1118` (`1,118v`), NOT `m49b`'s `d6_M1120` (`1,120v`)** — tag separately in all Move 50 tables; (b) `T3`'s `alpha` inversion (`0.51` on `I_367`, `0.39` on `I_1120`) ignored `r_1/r_0 = 1.012229 > 1` (`1.062661` at `d=5`, `1.075656` at `d=6`) — direct DFT gives `mean_w2_over_n = 0.423401` (`I_10`), `0.376349` (`I_33`), `0.418301` (`I_108`), `0.475169` (`I_367`); (c) `m49b`'s negative `u3/l2` values (`-0.3923`, `-0.4167`) are signed 8th-root artifacts of near-zero negative MC cube expectations (true $\|f\|_{U^3}^8 \ge 0$); (d) Prior art missed by `T4`: [`research/08_open_exploration/2026-12-19_theory2-theory3-gap-shearer/README.md`](../../2026-12-19_theory2-theory3-gap-shearer/README.md) (`Track A. Binary gap tilings`: `G = 1 - 1_S * 1_{{0,-1}^d}`); (e) `Cbar_7`'s Lovász-optimal kernel is **anisotropic** (`c_2 = 0.801938, c_3 = 0.356896`, eigs `[3.317667, 0.0, 0.0, 1.841166]`, `vt_cbar7 = 2.109916`), NOT uniform `u_1 = 0.445042` (`7/(1+4u_1) = 2.517834`).

---

## 2. The Surviving All-$n$ Proof-by-Contradiction Theorem Architecture

### 2.1 Primary Theorem (`M-T4-1` — Degeneracy-Safe Anisotropic Multi-Affine Staircase)

For any vertex-transitive graph $G$ with entrywise-nonnegative optimal Lovász kernel $W_* \succeq 0$ ($W_{*,ii}=1$, $W_{*,ij}=0$ on non-edges, $\mathbf{1}^\top W_*\mathbf{1} = |V|^2/\vartheta(G)$) satisfying $W_1 := I + A_G \ge W_*$ entrywise (verified on **all 5** calibration graphs: `C_5`, `C_7`, anisotropic `Cbar_7` with `c_2=0.801938 < 1, c_3=0.356896 < 1`, and `G_27` with `u_1=0.2 < 1`), set $W(t) := (1-t)W_* + t W_1$ for $t \in [0, 1]$ (on $C_7$, $s(t) = (1-t)u_1 + t \in [u_1, 1]$). Define:
$$M_n(\mathbf{t}) := \min_{p \in \Delta(V^n)} p^\top \!\left(\bigotimes_{i=1}^n W(t_i)\right) p, \qquad \Psi_n(\mathbf{t}) := \frac{1}{M_n(\mathbf{t})}, \qquad \gamma_k(t_0) := (\underbrace{t_0,\dots,t_0}_{k}, \underbrace{0,\dots,0}_{n-k}).$$
For **any** global minimizer $p^* \in \operatorname{Argmin} M_n(\gamma_k(t_0))$, let $\nu_j(\gamma_k(t_0); p^*) := t_0\,\partial_{t_j}((p^*)^\top \bigotimes_i W(t_i)\,p^*)/M_n(\gamma_k(t_0))$ (on $C_7$ at $s_0 = s(t_0)$, $\nu_j = (1 - u_1/s_0)\mu_j$, where $\mu_j = \mathbb{P}_{q_{\mathbf{s}}}[d_7(X_j, Y_j) = 1] \in [0, 1]$), and define the **degeneracy-safe** permutation-averaged activity (`A1` §4.2 fix):
$$\bar{\nu}_{n, k}(t_0) := \sup_{p^* \in \operatorname{Argmin} M_n(\gamma_k(t_0))} \frac{1}{k}\sum_{j=1}^k \nu_j(\gamma_k(t_0); p^*), \qquad \bar{\mu}_{n, k}(s_0) := \frac{\bar{\nu}_{n, k}(t_0)}{1 - u_1/s_0} \;\text{ (on } C_7\text{)}.$$
*(Why the `sup` fix is mandatory: `A1` proved `bar_mu_{n,k}(s_0)` is **non-unique** at degenerate faces — on `C_7^2` at `(1, u_1)`, `Psi_2 = 10.317667207394097 = 7 + vt_7` (`abs_err = 1.78e-15`), yet two runs gave `mu_1 = 0.013702` and `0.06365` vs `T4`'s `0.04514`, and `(1, 1)` gave `0.030350` vs `T4`'s `0.00000`. The inequality holds for **every** `p* in Argmin`, hence for the `sup`. Also **never** assume $\mu(s)$ is non-increasing in $s$: `A1` produced explicit counterexamples on `C_7^1 [0.65, 0.95]` (`0.148656 -> 0.165146`), `G_27 [0.205, 0.25]` (`0.449307 -> 0.487062`) & `[0.30, 0.60]` (`0.230769 -> 0.375000`), and `C_7^2 k=2 [0.75, 0.85]` (`0.047619 -> 0.052808`).)*

```
Target Contradiction Theorem (M-T4-1 — All-n Form):
  If there exist s_0 in (u_1, 1], theta_0 in (0, 1), and c > 0 such that
  liminf_{n->inf} (1/n) sum_{k=ceil(theta_0 n)}^n bar_mu_{n,k}(s_0) >= c,
  then Theta(C_7) < vartheta(C_7).

Exact Proof Chain:
  Assume Theta(C_7) = vartheta(C_7)
    --> [Lemma 1, PROVED — M-T4-1a (4 lines, zero C_1, zero G2, kink-safe)]
        For every n >= 1, every s_0 in (u_1, 1], and every p*_k in Argmin M_n(gamma_k(t_0)):
        f_k(t) := M_n(t_0^{k-1}, t, 0^{n-k}) = min_{p in Delta}(A_p + B_p t) is concave > 0,
        so f_k(0) <= f_k(t_0)(1 - nu_k). Averaging over S_k + Jensen on convex -ln(1-x)
        and telescoping k = 1..n (using M_n(t_0^n) <= M_n(1^n) = 1/alpha_n) yields:
          ln(vt_7) - (1/n) ln(alpha_n)
            >= (1/n) sum_{k=1}^n [ -ln(1 - (1 - u_1/s_0) bar_mu_{n,k}(s_0)) ]
            >= (1 - u_1/s_0) * (1/n) sum_{k=1}^n bar_mu_{n,k}(s_0).
        Taking limsup_{n->inf} under Theta(C_7) = vartheta(C_7) forces:
          (a) Psi_n(s)^{1/n} -> vartheta(C_7) uniformly on [u_1, 1]^n, AND
          (b) (1/n) sum_{k=1}^n bar_mu_{n,k}(s_0) -> 0  for EVERY s_0 in (u_1, 1]
              (hence bar_mu_{n, floor(theta n)}(s_0) -> 0 in L^1([0,1])).
    --> [Lemma 2, EXACT OPEN OBLIGATION — Open Lemma T4-1]
        Prove that for some fixed s_0 in (u_1, 0.58] (where random sets blow up as
        1.0048^k .. 1.0427^k and n-k coordinates sit on the B_0-orthogonal u_1 face),
        there exist theta_0 in (0, 1) and c > 0 with
          liminf_{n->inf} (1/n) sum_{k=ceil(theta_0 n)}^n bar_mu_{n,k}(s_0) >= c > 0.
        (Specifically: rule out any non-periodic near-code sequence I_n subset C_7^{box n}
        with |I_n| = vt_7^n e^{-eps_n n}, eps_n -> 0, whose uniform law u_{I_n} drives
        bar_mu_{n,k}(s_0) -> 0 simultaneously for a.e. theta in (0, 1)!)
    --> Contradiction:  0 = lim (ln vt_7 - (1/n) ln alpha_n) >= c (1 - u_1/s_0) > 0.  QED.
```

### 2.2 Crisp Separation: What Is **PROVED** vs **Exact Open Lemma(s)**

| Component | Status | Exact Mathematical Content / Barrier |
| :--- | :--- | :--- |
| **`M-T4-1a` coordinate-staircase inequality** | **`PROVED`** | Holds for all $G$ ($W_1 \ge W_* \ge 0$), all $n, k$, all $t_0 \in (0, 1]$, all $p^* \in \operatorname{Argmin}$ (even at kinks; `-ln M_n` is coordinate-wise **convex** — joint convexity not needed). `C_7^2`: `lhs >= rhs` verified at all 7 `s_0` (`0.56..1.00`); `C_7^2 (1, u_1) = 7 + vt_7` (`abs_err = 1.78e-15`). |
| **Isotropic `R30-1` / Danskin + `C_1 <= C_1^{opt} <= Phi_n`** | **`PROVED`** (implication only) | $\frac{1}{n}\ln\alpha_n = \ln\vartheta_7 - \int_{u_1}^1 \Lambda_n(s)\frac{ds}{s}$ and $\Delta_n(s) \le F_s(\Lambda_n(s))$; with `V_h > 0` guard, $C_1^{\mathrm{opt}} := \frac{2V_h^2}{\langle u, Ku\rangle_p} + E - \mathrm{Var}_q(a)$ satisfies $C_1 \le C_1^{\mathrm{opt}} \le \Phi_n$ and rescues `W6_C1` `S_62` (`-0.002049 -> +0.068514`, `c^* = 1.784365`). **Optional** under `M-T4-1`! |
| **Exact `W_B0_frac` sandwich + dual-scale $W_{1/2}/W_{u_1}$ + `T3-1` product decay** | **`PROVED`** | $0.947905^n \frac{1-M/\vartheta_7^n}{1-\rho} \le \mathrm{W\_B0\_frac}(I) \le 1.032481^n \frac{1-M/\vartheta_7^n}{1-\rho}$; dual-scale error `<= 2.26e-17`; `T3-1` proves raw `W_B0_frac -> 0` on all product codes & `C_5^{2k}×{0,2}^{\sqrt{n}}`. |
| **Exact `s_c = 1.000000` conflict-weight polynomials** | **`PROVED`** | `I_3686`: `min(s^4+s^5, s^3)`; `I_12143`: `min(2s^5+s^6, s^4+s^5, s^1)` (`err <= 1.11e-16`); explicit `a=1` private neighbors `[0,0,0,0,4,3,0]` and `[0,3,6,1,1,1,2,5]`. |
| **`exp206` `Y_1` single-`±3` shell $\mathcal{C}_1$ & `Q_H^+` `r_const`** | **`PROVED`** | `98.877%` of `Y_1`'s `B_0×comp` `Frob^2` (`10.318%` total) lies in `(0, 1)` (`10.202%`); `Q_H^+` `r_{1->2}=1.0775` is `60.99%` of constant-root `1.766760` (strictly obeys `S29-A1.5`). |
| **`Open Lemma T4-1` (Primary Open Obligation)** | **`OPEN`** | Prove $\liminf_n \frac{1}{n}\sum_{k=\lceil\theta_0 n\rceil}^n \bar{\mu}_{n, k}(s_0) \ge c > 0$ for some $s_0 \in (u_1, 0.58]$ and $\theta_0 \in (0, 1)$ (or isotropic width floor $s_{1/2}(n) - u_1 \ge \delta > 0$). **Crucial warning:** cannot be proved from soft $W_s$-positivity alone — must use binary integrality / `C_7`-specific non-existence of $|I_n| = \vartheta_7^n e^{-o(n)}$! |
| **Secondary Diagnostics (`T1-RII`, `T1-RIII-A/B`, `T2-C12-1`)** | **`OPEN / WOUNDED`** | `T1-RII` (`Chunk 23` `p_I^2`-in-`B_0` + `R_I` isometry) faces the $\varepsilon_n n \to \infty$ quantifier barrier (`||u_I||_2/||f_I||_2 = \Omega(1)` allows `2p_I u_I + u_I^2` cancellation). `T1-RIII-A` (`T_s` Markov channel) KL decays as `0.474^n`. `T1-RIII-B` (asymptotic oblique-idempotent functional) has no closed-form $\psi_n$. `T2-C12-1` (`m_n^{qc}(s)`) remains fixed-$k$ `NPA-2` (`S29-A1.5`). |

### 2.3 Parallel Equivalent Form (`Route I-Width`, Diagnostic Companion)
If `M-T4-1` is ever paired with isotropic `C_1^{opt} >= 0` (optional!), a single-point floor $\Delta_n(s_0) \ge c > 0$ at $s_0 \in (u_1, 0.58]$ implies $\Theta(C_7) \le \vartheta_7 \exp(-F_{s_0}^{-1}(c)(1 - u_1/s_0))$. Exact `T2` corridor table (with `C23` avg-$\Lambda$ caps on `[u_1, s_0]`):
- `s_0 = 0.56, c = 0.2150`: $x_0 = 0.05358$, `log_gap = 0.000482`, $\Theta \le 3.316067$, `C23` cap `1.978122`.
- `s_0 = 0.57, c = 0.2000`: $x_0 = 0.04836$, `log_gap = 0.001276`, $\Theta \le 3.313436$, `C23` cap `0.668956`.
- `s_0 = 0.58, c = 0.1900`: $x_0 = 0.04494$, `log_gap = 0.001940`, $\Theta \le 3.311236$, `C23` cap `0.405351`.
- `s_0 = 0.60, c = 0.0445` *(post-`C_7^5` collapse)*: $x_0 = 0.00730$, `log_gap = 0.000548`, $\Theta \le 3.315851$, `C23` cap **`0.229255`** (confirming `s_0 = 0.60` is **already too late**!).

### 2.4 Explicitly Retired / Superseded Routes (Do Not Spend Move 50–51 Cycles)

- **Naive Route II (`W_B0_frac -> 0`)** — `KILLED` (§1; `1.032481^n`, singleton `0.842247`, `KF_ch` `20v` `0.284037`, `T3-1`).
- **`M-T4-2` `>= 80%` `w_2/n >= 0.564` premise & Move 50-T4-2 PASS bar** — `KILLED` (§1; `10.31%–47.19%` vs `randMIS 27.8%`).
- **Move 48A custom 32c C99/OpenMP ADMM `d=3` `Tracial-NPA_2` build** — **Superseded/Deferred** (`T1` §2, `A1` §4.4; `Thm S29-A1.5` forces $\boxtimes$-supermultiplicativity for every fixed $k$, `d=3` quantum signed margin already shrinks `+0.401% -> +0.331%`, `56.4M–200M` nnz yields zero all-$n$ lifting theorem). *(Overrides `T4` Q3.3.)*
- **`T2-C12-1` (`m_n^{qc}(s)`)** — **Demoted** to secondary `[EXT-CONIC]` diagnostic (still fixed-$k$ `NPA-2`, `S29-A1.5`).
- **`Q_H^+` $H$-fibered coset-lifting** — **Retired** (`48B`/`49A`: `(Q_H^+)^2 in [17, 20] < 21`, `Q_H^+×C_7^2 = 43 < 48`, `Q_H^3` stalled at `84 < 96.23`, `ent_norm in [0.99415, 0.99608]` across all `8` `Q_26` lines on `I_1120`).
- **Linear homotopy $K_t = (1-t)W_{u_1}^{\otimes n} + t W_1^{\otimes n}$** — **Retired** (`T2`: $(\ln m_n^{\mathrm{lin}})'(t)/n \le 1/(nt) = O(1/n)$ at fixed $t$; $t = e^{-\gamma n}$ reverts to `T4-KILL-1`).
- **Prior sealed list (retained unchanged):** `ConicSubmultCollapse.lean`, `Thm S29-A1.5`, `T4-KILL-1` (`Phi_Sh`, `psi_n`, `Phi_{R_alpha}`, `psi_k^{Q_H^+}`), `47B` (`T4-C11-1`/`F16-C1`), `49B` (`CLOSE_T1_2_WY_U3`), `H_9^4/H_9^5/H_12^3` Schrijver polish, `M45-B` fiber MILP past `d=3`, duplicate weaker `B49` on `C_7^2/Cbar_7^2`, `Phi_R2`/`Phi_flat`/`RLT-3 A2`/`Cay(S_7)`/`Track M`/`Karp M_1`, and `Wall 7` indefinite Krein $k$-loop supertraces.

---

## 3. Updated Closed-Bucket Escape Table & 5-Graph Calibration Table

### 3.1 Closed-Bucket Escape Table (`OBSTRUCTION_MATRIX.json`: `49` `closed` + `B49` `positive-finite-d` + `B50` `closed-duplicate-diagnostic` = `51` total)

| Mechanism (Status) | Closed Buckets / Prior Walls Explicitly Escaped | Exact Hidden Assumption Broken | Remaining Unbroken Wall |
| :--- | :--- | :--- | :--- |
| **`M-T4-1` (`SURVIVES` — Primary)** | `T4-KILL-1` (`1.0048^k .. 1.4219^k` at `s_0 > u_1`); `B16` (no submodular rank); `B20–B22, B25–B26, B41–B42, B45` (not degree-2 / `u_1`-face); `B27, B51` (global all-$n$ simplex); `B34` (no Mayer/uniqueness/PS); `B38–B39`, `ConicSubmultCollapse`, `S29-A1.5` (non-conic, non-positive-map, non-fixed-$k$ NPA); `47B`, `49B` (`W(y)/U^3`); `socratic_step23` (continuous slice, not discrete pointwise LC); `M42-B` (proportional $\theta \in [\theta_0, 1]$, not fixed $n-k=5$); Route I `C_1 >= 0` & `G2` | Breaks isotropic differentiability/`C_1 >= 0` requirement AND `s = u_1` random-set flatness simultaneously via coordinate-wise multi-affine concavity on $[u_1, 1]^n$ | **Non-periodic $e^{-o(n)}$ near-code adversary** (`Open Lemma T4-1` must use binary integrality / `C_7` structure!) |
| **`T1-RI` / `C_1^{opt}` (`SURVIVES` — Companion)** | Same `T4-KILL-1`, `B20–B25, B45, B38–B39` escapes; rescues `W6_C1` `S_62` (`-0.002049 -> +0.068514`) | Optimizes scalar Schur parameter $c^* = V_h/\langle u, Ku\rangle_p$ (`V_h > 0`) instead of hard-coding $c = 1$ | Same `e^{-o(n)}` adversary + global `C_1^{opt} >= 0` unproved (`50-A` tests it!) |
| **`T1-RII` (`WOUNDED` — Secondary Diag.)** | `49B` (`CLOSE_T1_2_WY_U3`), `B12` (`U^2`), `B22` (`S_{3,abs}`), `B50` (`closed-duplicate-diagnostic`: allows `u_I != 0`), `B51` (`IDel`), `S29-A1.5` (global $P_I^2 = P_I$) | Couples global binary idempotence $\Pi_{B_0\setminus\{0\}}(p_I^2)$ to `47C`'s $\mathcal{C}_1$ single-`±3` shell (`R_I` isometry) instead of $W(y)/U^3$ | Quantifier barrier: `eps_n n -> inf` leaves `||u_I||_2/||f_I||_2 = Omega(1)`, allowing `2p_I u_I + u_I^2` cancellation |
| **`M-T4-2` dual-scale identities (`SURVIVES (proved)` math; `KILLED` `>=80%` premise)** | `B11, B16, B34, B12, 49B, T4-KILL-1` | Uses exact `S_n = 1_I * 1_{{0,1}^n} in {0,1}` (prior art: `2026-12-19_theory2-theory3-gap-shearer` `Track A`!) + $W_{1/2} - W_{u_1}$ | `>= 80%` `w_2/n >= 0.564` premise **refuted** (`10.3%–47.2%`); `E_{B_0}/eta_n` retained as diagnostic only |
| **`T2-C12-1` `m_n^{qc}(s)` (`WOUNDED` — Demoted `[EXT-CONIC]`)** | `T4-KILL-1`, `B20–B22, B25–B27, B45`, `B38–B39` (uses `B49` `positive-finite-d` sync 3-color PVM traces), `47C` Outcome B | Lifts `s > u_1` Danskin curve to non-abelian `NPA-2` retaining `Y_1` $\mathcal{C}_1$ coupling | Still fixed-level `k=2` `NPA-2` → inherits **`Thm S29-A1.5`** $\boxtimes$-supermultiplicativity |
| **`S4-PIVOT-1/2` (Lower / Equality)** | `B48` ($H_3 \to F_2(Q_H)$), `NonPerronBarrier` (no fixed periodic lattice / single `H` fiber) | Breaks `49A`'s fixed linear $H = \langle(1,b,c)\rangle$ foliation via layer-rotating nonlinear twists across all `8` `Q_26` lines | Must prove growth past `d=700` `C23` (`3.2588407547461085`) asymptotically |

### 3.2 5-Graph Calibration Table (`assert len(periods) == 1` Mandatory on Chiral Controls)

| Calibration Graph (Ground Truth) | `M-T4-1` (Staircase $\Psi, \bar{\mu}$) | `T1-RI` / `C_1^{opt}` & `kappa_n` | `E_{B_0}/eta_n`, `mean_w2/n` & `ext_1` / `s_c` | `Chunk 23` `norm_p2_B0` & `P_1(y)` | `T2-C12-1` (`m_n^{qc}(s)`, secondary) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1. `C_5`** (`I_5`, `C_5^2`, `vt=sqrt(5)`, `alpha_2=5`) | `Psi = 5.0` (`kkt=2.78e-17`), `bar_mu = 0` identically on `[u_1, 1]^2` | `Delta = Lambda = C_1 = 0` (`C_5^3` odd: `min C_1 = +0.1036`, `L/s: 0.2124 -> 0`) | `W_B0 = 3.11e-32`, `eta = 0`, `ext_1 = 0`, `min_deg = 2`, `s_c = u_1 = 0.6180` | `<= 6.66e-16`; `P_1|_{I^c} = 2` identically | `m_2^{qc}(s) = 1/5` on `[u_1, 1]` |
| **2. True $p=1$ `C_5^4 KF_chiral`** (`25v`, **`periods=1`**) | **`Psi = 25.0`** (`kkt=6.94e-18`), **`mus = [0.0, 0.0]`** at `(0.8, 0.8, u_1, u_1)` | `Delta = Lambda = C_1 = 0`, `s_* <= u_1` | `W_B0 = 1.99e-32`, `eta = 0`, `ext_1 = 0`, `min_deg = 2`, `s_c = u_1` (`20v` drop: `0.284037`, `w_2=0`) | `<= 6.66e-16`; `P_1|_{I^c} >= 2` | `m_4^{qc}(s) = 1/25` (classical rank-1 PVM) |
| **3. True $p=1$ `C_5^6 I_3^{ch}(f)` & $p=5$ `I_3(f)`** (`125v`) | `Psi = 125.0`, `bar_mu = 0` identically (`<= 1e-12`) | `Delta = Lambda = C_1 = 0`, `s_* <= u_1` | `W_B0 = 1.64e-32` (`I_3^{ch}` in `a1`), `2.05e-32` (`I_3` in `49B`), `ext_1 = 0`, `min_deg = 2`, `s_c = u_1` | `<= 6.66e-16`; `P_1|_{I^c} >= 2` | `m_6^{qc}(s) = 1/125` (classical rank-1 PVM) |
| **4. `W32.3` / anisotropic `Cbar_7`** (`c_2=0.801938, c_3=0.356896`, `vt=2.109916`, `alpha=2, alpha_2=4`) | Valid UB (`W_1 >= W_* >= 0` holds since `c_2, c_3 < 1`!): `Psi_2` drops `4.4517 -> 4.0000`, `bar_nu > 0` (never `< 2.0566`) | `min C_1 = +0.2874` (`Cbar_7^2`, `T2`), `L/s: 0.9288 -> 0.2070`, `Delta > 0` on `(0, t_*)` | `B_0 = {0, ±3}`, `eta > 0`, `ext_1 > 0` (`s_c = 1.0` for `{0, 1}`) | `norm_p2_B0 > 0`; `P_1` non-flat | `48A`: `S29 Cbar_7^2 = 4.059249`, `B49 = 4.2401` (`< vt^2`) |
| **5. Haemers `G_27`** (`SRG(27,10,1,5)`, `u_1=0.2`, `alpha=6 < Theta=7 < vt=9`) | `W_* = I + 0.2 A`; `Psi_1` drops `9 -> 6`, `bar_nu > 0` (`s_0=0.50`: `2.0^k` blowup) | `min C_1 = 0` (`49B`: Danskin `5.9179` vs `6`); `Lambda` non-monotone (`0.449->0.487`, `0.231->0.375`!) | Non-cyclic (`B_0=21d, comp=6d`); `1 - 6/9 = 1/3 > 0` | `norm_p2_B0 > 0.05` (test target); `d_I(y) >= 1` spread `> 0` | `47C`: `alpha_qc(G_27) = 7 < 9` (`m^{qc}(1) = 1/7`) |

*(Defect control also included in calibration: `C_5^{2k}×{0,2}^{m_n}` — `C_5^3`: `W_B0 = 0.222222, E_B0 = 0.125`, `C_5^5 KF_ch×{0,2}` (`p=1`): `W_B0 = 0.131148, E_B0 = 0.125, E_B0/eta = 1.059017`, `s_c = 1.0`, `Delta -> 0`.)*

---

## 4. Honest Distance-to-Proof Scorecard

| Track / Seam | Current Status (Post-Conv 12) | Distance to All-$n$ Proof / Concrete Next Gate |
| :--- | :--- | :--- |
| **`S1` — Primary Upper (`M-T4-1` + `T1-RI` width)** | **Proved reduction (`M-T4-1a`)**, **unproved core lemma (`Open Lemma T4-1`)**. `C_7^5@0.60` already collapsed to `Delta=0.0445, Lambda=0.0549`; `C_7^4, C_7^7, C_7^8` unmeasured at fine `s in [0.557, 0.585]`. | **Medium-far (empirical gate in Move 50):** First determine if `bar_mu_{n, floor(n/2)}(s_0)` (`s_0 in [0.560, 0.580]`) and `kappa_n = (s_{1/2}-u_1)/eps_n` stay bounded away from shrinking collapse on `C_7^{2..8}` (true `I_108`, `I_3686`, `I_12143`). Without a genuine `C_7` rigidity anomaly (`kappa_n` growing past `3.5` or `B_n^{0.5}(s_0)` non-decaying), proving `Open Lemma T4-1` remains fully open. |
| **`S1/S2` — `T1-RII` (`Chunk 23` `p_I^2`-in-`B_0` + `R_I`)** | **Diagnostic only (`WOUNDED`).** `d=2..6` (`I_1118`, NOT `I_1120`) showed `norm_p2_B0: 0.203 -> 0.191`, `R_{B_0}: 0.781 -> 0.895`; `d=7,8`, `I_3^{ch}(f)`, `G_27` unmeasured. | **Far** (must overcome `eps_n n -> inf` cancellation of `Pi_{B_0\{0\}}(p_I^2)` by `2p_I u_I + u_I^2`). Move 50 measures `d=7,8` + `I_1118` vs `I_1120` in seconds before investing proof effort. |
| **`S2` — Static/Dynamic `Tracial-NPA_2` (`48A`, `T2-C12-1`)** | **Deferred / Demoted (`WOUNDED`).** `48A` `d=2` certified; `d=3` hits `56.4M–200M` nnz AND `Thm S29-A1.5` kills fixed-$k$ asymptotic lifting. | **Blocked on new math** (`T1-RIII-B` asymptotic oblique-idempotent functional — no candidate $\psi_n$ exists). Secondary `[EXT-CONIC]` `m_2^{qc}(s)` only after Move 50 zero-matmul runs. |
| **`S3` — Non-submodular global rank / spectral functional** | **Open (`T1-RIII-B`).** Must simultaneously break `S29-A2.1`, `S29-A2.2`, `S29-A1.5`, `B16`, and pass `W32.3`. | **Far (research frontier)** — keep alive conceptually; no Move 50 compute assigned. |
| **`S4` — Equality / Lower-Bound Pivot (away from `Q_H^+`)** | **Pivoting off `Q_H^+` (`49A`).** `loc_sadd_cond` drift `0.2763 -> 0.2452` confounded by missing `d=7,8` nulls and `coll_max = 0.5157 / 0.7932` (`ent_norm_min = 0.9072 / 0.8666`, `se_M = 0.00716 / 0.00390`). | **Active (Move 50–51):** Run `d=7,8` `loc_sadd_cond` nulls FIRST; execute **`S4-PIVOT-1`** (layer-twisted non-$H$-fibered row-dependent substitution JSR rotating across all `8` `Q_26` lines + continuous torus / `8/13`-block non-periodic gluings past `d=700 C23`); run **`S4-PIVOT-2`** (nonlinear chiral `S_add`-avoiding foliations) **only if** `d=7,8` nulls confirm `loc_sadd_cond` anomaly `> 3 sigma`. |
| **`S5/S6` — `Q_H` / `Q_H^+` finite-`d` certificates** | `48B` proved `alpha((Q_H^+)^2) <= 20 < 21` (`RIG_UB(20.5) < 0`). `Q_H` (`26`-reg) itself has no `Theta(Q_H) < vt(Q_H)` proof yet. | **Low priority one-way check** (Move 51 optional `[EXT-CONIC]`: killing `Q_H` closes only the one-way `S4` shortcut, never $\Theta(C_7) < \vartheta(C_7)$). |

---

## 5. Executable, Strictly Zero-Matmul Moves 50–51 Build & Test Blueprint

### 5.1 Move 50 — Unified Zero-Matmul Falsifier (`wick` 32c CPU, `AST = 0`, Zero Conic Solver)

- **Target hardware & hygiene:** Remote **`wick` 32c CPU** (`/home/callard/shannon`, `.venv/bin/python`, `TMPDIR=/home/callard/shannon/scratch`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, pure C99/OpenMP 1D cyclic axis stencil `apply_ws_per_axis(double s[n])` + radix-7/radix-5 DFT + bitmask/hash, **strictly zero matmul, `AST = 0`**, delete compiled `.so`/binaries before commit; local macOS only for tiny `N <= 500` unit checks, 1t).
- **Script:** `move50/m50_conv12_falsifier_wick.py` (single fused C99+Python runner, 4 self-contained parts):

#### Part 50-A — Product-Seeded `s in [0.557, 0.62]` Sweep, `M-T4-1` Staircase, `C_1^{opt}`, & `kappa_n`
- **Mandatory `m49b` Bug Fixes (all 6 suboptimal/saddle rows MUST be eradicated):**
  - Seed **true `C_7^4` (`I_108`, NOT `I_10^2`!)** and explicitly inject **all** lower-$d$ product/code states into the multi-start pool for every `(n, s)`:
    - `C_7^3`: `{W6_B3 p*, p_2 ⊗ p_1, I_33}` *(fixes `m49b` `C_7^3 @ 0.60`: `0.028606 > 0.028439`)*.
    - `C_7^4`: `{I_108, p_2^2, p_3 ⊗ p_1, p_4_multi}` *(fixes `m49b` `C_7^4` `I_10^2` saddle, `supp = 100` at `s=1`)*.
    - `C_7^5`: `{p_2^2 ⊗ p_1, p_2 ⊗ W6_B3, p_2 ⊗ p_3, I_367}` *(fixes `m49b` `C_7^5 @ 0.56`: `0.002518 > 0.002510`; preserves genuine beat at `0.60`: `0.0026467`)*.
    - `C_7^6`: `{p_2^3, W6_B3^2, p_2 ⊗ p_4, I_1120, I_1118}` *(fixes `m49b` `C_7^6 @ {0.56, 0.58, 0.60}`: `0.0007620 > 0.0007576`, `0.0007934 > 0.0007854`, `0.0008169 > 0.0008088`)*.
    - `C_7^7` (`823,543v`, `~6.6 MB/vec` in L3): `{p_2^2 ⊗ W6_B3, p_2 ⊗ p_5, p_3 ⊗ p_4, I_3686}`.
    - `C_7^8` (`5,764,801v`, `~46 MB/vec`): `{p_2^4, p_2 ⊗ p_6, p_3 ⊗ p_5, p_4^2, I_12143}` + sparse/hybrid SPG seeded from `I_12143` + 1-hop/hole neighbors + uniform.
- **Grids:**
  1. **Isotropic fine grid:** `s in {0.557, 0.560, 0.563, 0.566, 0.569, 0.572, 0.575, 0.580, 0.585, 0.590, 0.600, 0.620, 0.700, 1.000}` on `C_7^{2..8}` (to `kkt_gap <= 1e-9`). Record `(m, kkt_gap, supp, H/n, Delta_n, Lambda_n, Lambda_n/s, C_1, C_1^{opt} [guard V_h == 0 -> skip/nan], c^*, s_*(n) := inf{s : supp <= 2|I_n|}, kappa_n := (s_{1/2}(n) - u_1)/eps_n)` where $s_{1/2}(n)$ solves $\Lambda_n(s_{1/2}) = 0.10$.
  2. **`M-T4-1` anisotropic staircase:** `gamma_k(s_0) = (s_0^k, u_1^{n-k})` for ALL `k = 1..n` at **`s_0 in {0.560, 0.570, 0.580, 0.600, 0.750, 1.000}`** (NOT `0.60` alone!) plus `Track M` boundary `(1^k, u_1^{n-k})`, on `C_7^{2..6}` (and `k in {1, floor(n/2), n-1, n}` on `C_7^{7,8}` if wall-time allows). Record `Psi_{n,k}`, degeneracy-safe `bar_mu_{n,k}(s_0)` (multi-restart max + exact `S_k` avg), `B_n(s_0)`, and proportional tail `B_n^{0.5}(s_0)`.
  3. **Local-KKT `C_1^{opt}` / `Phi_3` stress check:** Support-swap basin hopping on `C_7^3` at `s in {0.58, 0.60}` seeded from `W6_C1` `S_62` (`C_1 = -0.002049, C_1^{opt} = +0.068514`); compute `Phi_3` via zero-matmul CG solve of $(K|_T)^{-1} u$.
- **Exact 5-Graph Calibration (mandatory `assert len(periods) == 1` on chiral controls):**
  - `C_5^2` (`I_5`), `C_5^{3,5,7}` defect controls (`I_{2k}×{0,2}`), **`p=1` `KF_chiral` (`25v`)**, **`p=1` `I_3^{ch}(f)` (`125v`)** & **`p=5` `I_3(f)` (`125v`)**, **anisotropic `Cbar_7^{2,3}`** (`c_2 = 0.801938, c_3 = 0.356896`), and **`G_27^1`** (`u_1 = 0.2`, `s_0 in {0.25, 0.50}`).

#### Part 50-B — `d=7,8` `loc_sadd_cond` Nulls + `E_{B_0}/eta_n` + Repaired `Chunk 23` (`I_1118` vs `I_1120`) + `P_1(y)` + `ext_1`
- **`d=7,8` `loc_sadd_cond` random-MIS nulls:** `>= 5` independent trials each on `C_7^7` and `C_7^8` (plus `I_3686`, `I_12143` orbit-decomposed `coll_max` / `ent_norm_min` check) to resolve `49A`'s confound.
- **Scale-invariant `E_{B_0}(I_n)/eta_n` + exact `mean_w2_over_n` + `W_B0_frac` sandwich check:** Run exact zero-matmul radix-7 DFT on `I_10, I_33, I_108, I_367, I_1118, I_1120, I_3686` (`823,543v`, `~0.2 s`!), and verify `[0.947905^n * fac, 1.032481^n * fac]` containment to `1e-12` (do **not** use `r_1`-ignoring `alpha` inversion; do **not** apply `M-T4-2`'s killed `>= 80%` gate!).
- **Repaired `Chunk 23` (`T1-RII`) extension:** Compute exact `eps_lov == beta_2` (tol `1e-12`), `gamma_tilt` vs `ln(2.064962) = 0.7251` ceiling, `norm_p2_B0 := ||Pi_{B_0\{0\}}(p_I^2)||_2`, and `R_{B_0} := norm_p2_B0 / ||u_I||_2` on `I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)`, `p=5 I_3(f)`, anisotropic `Cbar_7^{2,3}`, `G_27`, `I_10, I_33, I_108, I_367`, **`I_1118` (explicitly separate from!) `I_1120`**, **`I_3686`**, and **`I_12143`**.
- **Outside-vertex exact histograms:** `P_1(y) = |I ∩ N[y]| in Z_{>=0}` on `I^c` (`T1-RIII-A` diagnostic) + exact `ext_1` table on `I_1..I_8` (confirming `I_3686` `a=3` / `a=1 [0,0,0,0,4,3,0]` and `I_12143` `a=1 [0,3,6,1,1,1,2,5]`).

#### Exact Binary PASS / KILL Criteria for Move 50

| Sub-Test | **PASS (Advance in Move 51)** | **KILL / Close Sub-Claim** |
| :--- | :--- | :--- |
| **Calibration (all 5 graphs)** | `KF_chiral` & `I_3^{ch}(f)` (`periods==1`): `max |bar_mu| <= 1e-10`, `norm_p2_B0 <= 1e-12`, `W_B0 <= 1e-29`, `ext_1 == 0`; `G_27`: `B_1(0.50) > 0.15`, `norm_p2_B0 > 0.05`; `Cbar_7^{2,3}` anisotropic `Psi >= 4.000` (no `W32.3` violation). | Any violation halts & flags implementation bug before reading `C_7` rows. |
| **`50-A` `M-T4-1` / `s_0 in [0.560, 0.580]`** | At some fixed `s_0 in [0.560, 0.580]`: `B_n^{0.5}(s_0) >= 0.008` and `bar_mu_{n, floor(n/2)}(s_0) >= 0.08` across `n = 4..8`, **and** `Delta_n(s_0) >= 0.10` with `s_*(n) >= 0.565` for `n = 5..8` (`kappa_n` growing past `3.5` vs flat `C_5^{3,5,7}`!). | `bar_mu_{n, floor(n/2)}(s_0)` falls with ratio `<= 0.75`/step at every `s_0 >= 0.560`, OR `Delta_{7,8}(0.58) < 0.05`, OR `kappa_n <= 3.0` matching `C_5^{3,5,7}` (confirms shrinking-layer equality behavior!). |
| **`50-A` `C_1` / `C_1^{opt}` / `LC`** | `C_1 >= -1e-9`, `C_1^{opt} >= -1e-9`, `Lambda_n/s` non-increasing on all certified global minima (`n <= 8`). | Certified `C_1 < -1e-6` (`kkt <= 1e-9`) kills global `C_1 >= 0`; `C_1^{opt} < -1e-6` kills Schur surrogate; `Lambda_n(s_2)/s_2 > Lambda_n(s_1)/s_1 + 1e-5` kills `LC`; `S_62`-hop `C_1^{opt} < -1e-6` kills `C_1^{opt}`-from-KKT. |
| **`50-B` `loc_sadd_cond` nulls** | `I_3686` & `I_12143` `loc_sadd_cond` drop **`> 3 sigma`** below matched `d=7,8` random-MIS nulls across `>= 2` orbits (independent of `coll_max` spikes) → triggers `S4-PIVOT-2`. | Matched `d=7,8` nulls give `loc_sadd_cond <= 0.258` (or within `2 sigma` of `I_3686`/`I_12143`) → retires `loc_sadd_cond` as an anomaly; focus `S4` strictly on `S4-PIVOT-1`. |
| **`50-B` `Chunk 23` (`T1-RII`)** | `R_{B_0} > 0.90` on `I_3686, I_12143` (extending `0.781 -> 0.895`), `norm_p2_B0 >= 0.15`, and `gamma_tilt < 0.70` (away from `0.7251` ceiling). | `norm_p2_B0 < 0.10`, OR `R_{B_0} < 0.85`, OR `gamma_tilt` drifts monotonically toward `0.7251` → closes naive `T1-RII` proof effort. |

*(Additional `50-B` diagnostic: flag `E_{B_0}/eta_n > 1.0892^{0.7n}` if extreme $|\xi_j|=2$ localization appears; otherwise record `<= 1.35` as confirming `T3-1`.)*

### 5.2 Move 51 — Conditional Follow-On Tracks (Zero-Matmul Primary + Optional `[EXT-CONIC]`)

1. **`51-A` (`S4-PIVOT-1` — Zero-Matmul `wick` 32c CPU, runs unconditionally):** Build `move51/m51_s4_pivot_twisted_jsr_wick.py` (pure `uint8` bitmask/popcount, zero matmul, `AST = 0`): row-dependent multi-template substitution matrices $M_\sigma$ (size `<= 64`) indexed by **nonlinear `p=1`** keying maps rotating across **all `8` `Q_26` lines** $H_i$ between layers (plus `8/13`-Diophantine non-periodic 7-layer gluings on `d = 9..13` and continuous-torus $(\mathbb{R}/3.5\mathbb{Z})^n$ perturbations past `d=700 C23`'s `3.2588407547461085`). **Binary gate:** strictly beat `C23` (`> 3.2588407547461085`) asymptotically via Gripenberg/invariant-polytope JSR lower bound, or quantify exact decay below `3.258841`.
2. **`51-B` (`S4-PIVOT-2` — Conditional ONLY on `50-B` `> 3 sigma` `loc_sadd_cond` anomaly):** Test nonlinear chiral `S_add`-avoiding foliations $\{(t, a+2t, b+3t)+\delta(a,b)\}$ in $\mathbb{Z}_7^3, \mathbb{Z}_7^4$ (zero-matmul bitmask/ILS, **pass:** strictly beat `Q_H` `21` / `Q_H×C_7^2` `48` lift rate or push free `C_7^n` past `3.258841`).
3. **`51-C` (`Open Lemma T4-1` Proof Sprint — Analytic, conditional on `50-A` PASS):** If `50-A` holds `bar_mu_{n, floor(n/2)}(s_0) >= 0.08` and growing `kappa_n > 3.5`, extract the exact `n-k` $u_1$-face boundary coupling driving `bar_mu` up at `s_0 in [0.560, 0.580]` and draft the Lean-target proof outline of `Open Lemma T4-1` (checking whether `u_1 + u_1^2 = 0.862937 < 1` enforces minimum outside degree `>= 3` on $C_7$ vs `2` on $C_5$).
4. **`51-D` (Optional `[EXT-CONIC]` Diagnostic — Demoted behind `50-A/B` & `51-A`):** Run `m_2^{qc}(s)` (`T2-C12-1`) on `C_7^2`, `Cbar_7^2`, `C_5^2`, `G_27` at `s in {0.56, 0.58, 0.60, 0.75, 1.00}` using **`CLARABEL` with `chordal_decomposition_enable=False` `[EXT-CONIC]`** (plus `Q_H^2` one-way check; **NOT** Move 48A's `56M–200M`-nnz `d=3` ADMM build!). Purpose: purely diagnostic measurement of whether `Y_1` $\mathcal{C}_1$ modes keep `Lambda_2^{qc}(s)` elevated in `(u_1, 0.58]`, tagged explicitly as subject to `Thm S29-A1.5`.

---

## 6. Hygiene Receipt
- Only `memos/06_A2_conv12_contradiction_blueprint.md` written.
- `ShannonC7/`, `papers/`, `RESULTS.md`, `docs/OBSTRUCTION_MATRIX.json`, all prior campaigns, and `memos/00..05` untouched.
- Zero unverified numbers invented; all quantitative figures sourced verbatim from `checks/a1_conv12_probes.json` and Round-1 memos (`T1–T4`, `A1`).
- Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open).
