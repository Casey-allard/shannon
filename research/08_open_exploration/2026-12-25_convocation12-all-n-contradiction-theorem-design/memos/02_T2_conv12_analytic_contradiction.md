# Convocation 12 — Chair T2 Memo (Analytic Fourier Theorist): All-$n$ Contradiction Architecture, Exact `W_B0_frac` Sandwich, and `s > u_1` Falsification

- **Date:** 2026-12-25
- **Role:** Chair T2 — Analytic Fourier Theorist (`Casey-allard/shannon`)
- **Anchor:** `origin/main` `486daa4d8` (post-Move 49)
- **Corridor (unchanged, both branches open):** `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`d=700` `C23`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`log-gap = 0.0178903522`).
- **Write scope:** This memo file only. Zero other files modified; `ShannonC7/`, `papers/`, `RESULTS.md`, `docs/OBSTRUCTION_MATRIX.json`, and prior campaigns untouched.
- **Compute hygiene:** All local checks ran strictly zero-matmul, single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`).

### Prior-Art Query Receipts (Run Before Proposals)

- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams` → returned 6 open seams `S1`–`S6` (noting `S1` updated for `T4-KILL-1` and `eta=0^+` equicontinuity).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "Danskin"` → `0` buckets, `0` seams.
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "C_1"` → `0` buckets, `1` seam (`S1`).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "Fourier"` → `9` buckets (`B09, B12, B17, B18, B19, B35, B45, B50, B51`), `1` seam (`S1`).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "hypercontractivity"` → `1` bucket (`B09`), `1` seam (`S1`).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "uncertainty"` → `0` buckets, `1` seam (`S1`).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "hard-core"` → `1` bucket (`B34`).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "Danskin OR R30-1 OR C_1" --raw` → `0` hits.
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py 'W_B0 OR W_B0_frac OR "void complement"' --raw` → `8` hits (Move 49B, Conv 11 `T1-2` / `A1`, Conv 12 brief).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py 'hypercontractivity OR "Brascamp-Lieb" OR SDPI OR Bonami' --raw` → `8` hits (`stage29`, `operation_c7_crash`, `pan-math-synthesis`, Conv 11 `T2`).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py '"hard-core" OR "Donoho-Stark" OR "uncertainty principle" OR "binary support"' --raw` → `8` hits (`stage17`, `upper_attack_v6`, `socratic_step23`, `c7_discovery_lab`, `c7_frontier_v2`, `E5_T3`, `gen25`).
- Direct source checks: `move49/README.md`, `move49/m49b_s_gt_u1_and_t1_2_wick.py`, `move49/m49b_out.json`, `move47/README.md`, `WAVE6/W6_C1.md`, `WAVE6/W6_SP.md`, `2026-12-18_c1-sp-stress-test/README.md`, `2026-12-18_u1-renyi2-stability/README.md`, and `conv11/memos/02_T2_conv11_analytic_audit.md`.

---

## Executive Summary (4 Crisp Findings)

1. **Exact `W_B0_frac` Sandwich Theorem (catches the subtle flaw in naive Route II):** Because $W = 1 - \mathbf{1}_I * \mathbf{1}_{\{0,1\}^n}$, we prove for **every** independent set $I \subseteq C_7^{\boxtimes n}$ of size $M$ ($\rho = (2/7)^n M$):
   $$\left(\frac{2\vartheta_7}{7}\right)^n \frac{1 - M/\vartheta_7^n}{1 - \rho} \;\le\; \mathrm{W\_B0\_frac}(I) \;\le\; \left(\frac{2\cos^2(2\pi/7)}{1 + 2u_1\cos(4\pi/7)}\right)^n \frac{1 - M/\vartheta_7^n}{1 - \rho},$$
   with bases **`0.947905^n`** and **`1.032481^n`** (verified 4/4 on Move 49B: `I_10, I_33, I_367, I_1120`). Thus `W_B0_frac = 0` on `C_5` and `P_n` is purely $1 - M/\vartheta^n = 0$, a **singleton** ($M=1, n=6$) already has `W_B0_frac = 0.8423` ($\sim 0.9717^n \to 0$), and under $\Theta = \vartheta$ with $M_n = \vartheta_7^n e^{-\sqrt{n}}$, the true $W_{u_1}$-weighted $B_0$ energy ratio tends to **$1$** (not $0$) while the sandwich widens to $[0.00475, 24.44]$ at $n=100$. Naive `W_B0_frac -> 0` cannot prove $\Theta < \vartheta$ without closing both the $1.032481^n$ upper base and the $M_n = \vartheta_7^n e^{-\eta_n n}$ gap.
2. **Route I window narrowed to `(u_1, 0.58]` + new tighter surrogate $C_1^{\mathrm{opt}} \ge C_1$ + `46/46` empirical `C_1 >= 0` pass:**
   - Verified `C_1 >= 0` AND `Theta_n >= 0` globally on `C_5^3` (odd power, seeded with `I_10`, `min C_1 = +0.1036`, `kkt <= 4.1e-15`), `Cbar_7^2` (`+0.2874`), `(K_1+K_2)^2`, `(K_1+C_5)^2`, `P_5^2`, `C_6^2`, `K_{2,3}^2`, `(C_7+chord)^2`, and **40/40 random $G^{\boxtimes 2}$ graphs**.
   - **New surrogate:** Optimizing the scalar $c$ in the 1-step Schur bound yields $C_1^{\mathrm{opt}} := \frac{2 V_h^2}{\langle u, K u\rangle_p} + E - \mathrm{Var}_q(a) \ge C_1$, which turns **`W6_C1`'s exact rational `S_62` (`C_1 = -0.002049`) strongly positive (`+0.068514`)** and stays huge on `C_7^{2,3,5}` (`+0.315 .. +2.486`).
   - **Important `m49b` seed audit & `s_0 = 0.60` collapse:** `m49b` missed strictly lower products at `C_7^3 @ 0.60` (`p*`), `C_7^5 @ 0.56` (`p_2^2\otimes p_1`), and `C_7^6 @ {0.56, 0.58, 0.60}` (`p_2^3, p*^2`), while **`C_7^5 @ 0.60` genuinely beat both products** (`2.6467e-3 < 2.6520e-3`) and collapsed to `Delta_5 = 0.0445, Lambda_5 = 0.0549` (`supp = 647` hugging `I_367`). Because `C23` caps the average of $\Lambda_n$ on `[u_1, 0.60]` at `0.2293` (`int_{u_1}^{0.60} ds/s = 0.07804`), Route I's active window is **`s_0 in (u_1, 0.58]`**, NOT `0.60`.
   - **Exact linear-homotopy no-go:** $K_t = (1-t) W_{u_1}^{\otimes n} + t W_1^{\otimes n}$ gives *unconditional* log-concavity in $t$, but fails because $\frac{1}{n}(\ln m_n^{\mathrm{lin}})'(t) \le \frac{1}{nt} = O(1/n)$ at fixed $t$, and $t = e^{-\gamma n}$ reverts to `T4-KILL-1`.
3. **Exact missing lemma + Route III (`T2-C12-1`):** Even if `LC` ($\Phi_n \ge 0$ or $C_1^{\mathrm{opt}} \ge 0$ or $C_1 \ge 0$) holds for ALL $n$, $u_{I_n}$ with $|I_n| = \vartheta_7^n e^{-o(n)}$ satisfies $\Delta_n = \Lambda_n = 0$ identically — so **Route I still requires a binary/non-abelian obstruction against $|I_n| = \vartheta_7^n e^{-o(n)}$ at $s_0 \in (u_1, 0.58]$**. Our sharpest Route III candidate (`T2-C12-1`) lifts Danskin's `s > u_1` curve to synchronous 3-color tracial NPA-2 $m_n^{\mathrm{qc}}(s)$, injecting `47C`'s `Y_1 ±3` off-$B_0$ cross-modes directly into `(u_1, 0.58]`.
4. **Exact Q3 proof of `s_c = 1.000000` (5/5 match on `I_3686` and `I_12143`):** A single private neighbor forces $s_c = 1.0$. `I_3686` matches `min(s^4+s^5, s^3)` and `I_12143` matches `min(2s^5+s^6, s^4+s^5, s^2)` to $\le 5\times 10^{-6}$ (rounding precision) across all 5 grid points in `m49b_out.json` — a finite-$n$ extreme-value artifact unrelated to $\Theta < \vartheta$ vs $\Theta = \vartheta$.

---

## 1. Q1 — Concrete All-$n$ Contradiction Proof Architectures (and Exact Missing Lemmas)

### 1.1 Route I (`s > u_1` Danskin / `C_1 >= 0` / $C_1^{\mathrm{opt}} \ge 0$ / Interval Floor)

Recall for $W_s := I + s A(C_7)$, $m_n(s) := \min_{p\in\Delta(\mathbb{Z}_7^n)} p^\top W_s^{\otimes n} p$, $q(x,y) := p_x p_y s^{a(x,y)}/m_n(s)$, $E = \mathbb{E}_q[a] = n\Lambda_n(s)$, $h(x) = \mathbb{E}_q[a\mid X=x]$, $u = h-E$, $V_h = \mathrm{Var}_p(h)$, $K_{xy} = p_y W_{xy}/m_n(s)$ ($K|_T \succeq 0$ by 2nd-order KKT):
$$\frac{1}{n}\ln\alpha(C_7^{\boxtimes n}) = \ln\vartheta_7 - \int_{u_1}^1 \Lambda_n(s)\,\frac{ds}{s}, \qquad \Delta_n(s; p) := \frac{H(p)+\ln m_n(s)}{n} \le F_s(\Lambda_n(s)) = h_2(\Lambda_n(s)) + \Lambda_n(s)\ln(2s).$$
Moreover, by `W6_C1` §1–§3 (with corrected chain direction $\Theta_n \ge 0 \implies C_1 \ge 0 \implies \Phi_n \ge 0$):
$$-s^2(\ln m_n)''(s) = \Phi_n(s) = 2\langle u, (K|_T)^{-1} u\rangle_p + \sum_{i=1}^n \mathbb{E}_q[a_i]^2 - \sum_{i\ne j}\mathrm{Cov}_q(a_i, a_j),$$
and we introduce the **strictly tighter 1-step Schur surrogate** (maximizing $4cV_h - 2c^2\langle u, Ku\rangle_p$ over $c \in \mathbb{R}$, with $c^* = V_h / \langle u, Ku\rangle_p \ge 1$):
$$\Theta_n \;\le\; C_1 \;\le\; C_1^{\mathrm{opt}} := \frac{2 V_h^2}{\langle u, K u\rangle_p} + E - \mathrm{Var}_q(a) \;\le\; \Phi_n, \qquad \langle u, K u\rangle_p = V_h - \tfrac{1}{2}\mathbb{E}_q[(h(X)-h(Y))^2].$$

#### (a) Architecture for `C_1 >= 0` (or `C_1^{opt} >= 0` / `Phi_n >= 0`) for All $n$

- **Exact obstruction from `W6_C1`:** At `(n=3, s=3/5)`, exact rational strict local KKT minimum `S_62` (`m = 0.0287362 > m_B = 0.0284386`, `61/61` Bareiss pivots positive!) satisfies **`C_1 = -0.002049 < 0`** while **`C_1^{opt} = +0.068514 > 0`** (`c^* = 1.7844`) and **`Phi_3 = +1.7472 > 0`**. Thus **no** proof from KKT + `K_T >= 0` + same-support minimality can prove `C_1 >= 0`.
- **Why global strong-product minimizers stay strongly positive (verified `46/46`):**
  - On `C_5^3` (odd power, seeded with exact `I_10`, `kkt <= 4.1e-15`): `min C_1 = +0.1036`, `min Theta_3 = +0.0520`, `L/s` strictly decreases `0.2124 -> 0.0000` (`supp = 20` on `0.625..0.95`, `supp = 10` at `1.0`).
  - On `Cbar_7^2`: `min C_1 = +0.2874`, `min Theta_2 = +0.2874`, `L/s: 0.9288 -> 0.2070`.
  - On `(K_1+K_2)^2`, `(K_1+C_5)^2`, `P_5^2`, `C_6^2`, `K_{2,3}^2`, `(C_7+chord)^2`, and **40/40 random $G^{\boxtimes 2}$ graphs** ($q \in \{6,7\}$, $p_{\text{edge}} \in [0.25, 0.75]$, $s \in \{0.2, 0.4, 0.6, 0.8\}$): **`0` violations** of `C_1 >= 0` (min seen `0.0`).
  - **Algebraic mechanism distinguishing strong products from `W6_C1` local traps:** For a general matrix $W_s = I + s^2 A_2$ (isolated $a=2$ edge), $m(s) = (1+s^2)/2$ gives $(\ln m)'' = 2(1-s^2)/(1+s^2)^2 > 0$ (log-convex!). In a **strong product** $G^{\boxtimes n}$, every $a=2$ pair $(x_1, x_2), (y_1, y_2)$ induces intermediate $a=1$ vertices $(x_1, y_2), (y_1, x_2)$ governed by **outside-support copositivity** $(W_s^{\otimes n} p)_z \ge m_n(s)$ — suppressing pure-$a=2$ clustering ($\mathrm{Cov}_q(a_i, a_j)$) relative to the Schur response $2\langle u, (K|_T)^{-1} u\rangle_p$.
- **Check `C_1^{opt}` on Move 49B (`C_7^{2,3,5}`):**
  | Graph | `s=0.56` (`C_1 / C_1^{opt}`) | `s=0.58` (`C_1 / C_1^{opt}`) | `s=0.60` (`C_1 / C_1^{opt}`) | `s=0.70` (`C_1 / C_1^{opt}`) |
  | :--- | ---: | ---: | ---: | ---: |
  | `C7^2` | `+0.2874 / +0.4857` | `+0.2697 / +0.3944` | `+0.2606 / +0.3428` | `+0.1236 / +0.1236` |
  | `C7^3` | `+0.4746 / +0.9027` | `+0.3448 / +0.6513` | `+0.2570 / +0.4207` | `+0.0979 / +0.1128` |
  | `C7^5` | `+1.1410 / +2.4863` | `+0.6255 / +1.1248` | `+0.1973 / +0.3152` | `+0.0355 / +0.0507` |
- **Two exact missing lemmas for Route I(a):**
  1. **Lemma I(a)-LC:** Prove $\Phi_n(s) \ge 0$ (or $C_1^{\mathrm{opt}} \ge 0$, or $C_1 \ge 0$) for all $n$ and a.e. $s \in [u_1, s_0]$ using **multi-vertex outside-support copositivity** of $Q = W_s^{\otimes n} - m_n(s) J \in \mathcal{COP}_N$ (specifically, the $a=1$ bridge vertices between $a\ge 2$ support pairs). *Open check:* Test whether $C_1^{\mathrm{opt}} \ge 0$ or $\Phi_n \ge 0$ can even fail at a strict local KKT point!
  2. **Lemma I(a)-PF (Single-Point Floor at $s_0 \in (u_1, 0.58]$):** Prove $\Delta_n(s_0) \ge c > 0$ (or $\Lambda_n(s_0) \ge x_0 > 0$) for all $n$.
- **Quantitative corridor table if Lemma I(a)-LC holds (`log_gap = F_{s_0}^{-1}(c)\,(1 - u_1/s_0)`):**
  | $s_0$ | Floor $c$ | $x_0 = F_{s_0}^{-1}(c)$ | $1 - u_1/s_0$ | Implied `log_gap` | Implied $\Theta(C_7) \le$ | `C23` cap on $\bar\Lambda_{[u_1,s_0]}$ |
  |---:|---:|---:|---:|---:|---:|---:|
  | `0.56` | `0.2150` | `0.05358` | `0.00900` | `0.000482` | `3.316067` | `1.9781` |
  | `0.57` | `0.2000` | `0.04836` | `0.02639` | `0.001276` | `3.313436` | `0.6690` |
  | `0.58` | `0.1900` | `0.04494` | `0.04318` | `0.001940` | `3.311236` | `0.4054` |
  | `0.60` | `0.1600` | `0.03555` | `0.07507` | `0.002668` | `3.308826` | `0.2293` |
  | `0.60` | `0.0445` | `0.00730` | `0.07507` | `0.000548` | `3.315851` | `0.2293` |
  *(Using the directly observed $\Lambda_n(0.58) \in [0.1647, 0.1841]$ gives `log_gap = 0.0071–0.0079`, $\Theta \le 3.2914–3.2942$.)*
- **Critical `m49b` suboptimality & `s_0 = 0.60` collapse catch:**
  - `m49b` missed strictly lower product energies at `C_7^3 @ 0.60` (`2.8606e-2 > W6_B3 p* = 2.8438e-2`), `C_7^5 @ 0.56` (`2.5182e-3 > p_2^2\otimes p_1 = 2.5103e-3`), `C_7^6 @ 0.56` (`7.6203e-4 > p_2^3 = 7.5763e-4`), `C_7^6 @ 0.58` (`7.9344e-4 > p_2^3 = 7.8545e-4`), and `C_7^6 @ 0.60` (`8.1688e-4 > p*^2 = 8.0872e-4`).
  - Conversely, **`C_7^5 @ 0.60` genuinely beat both products** (`2.6467e-3 < p_2\otimes p* = 2.6520e-3`, `1/367 = 2.7248e-3`) and collapsed to `Delta_5 = 0.0445, Lambda_5 = 0.0549, Theta_5 = +0.0202` (`supp = 647` halo around `I_367`). Because $\delta_5(I_{367}) = 0.01819 \approx \delta_{C23} = 0.01789$ and $\int_{u_1}^{0.60} ds/s = 0.07804$, **`C23` itself forces $\bar\Lambda_{[u_1,0.60]} \le 0.2293$**, proving any $c \approx 0.18$ uniform floor must live in **`(u_1, 0.58]`**, not at `0.60`.

#### (b) Direct Interval Floor $\Delta_n(s) \ge c > 0$ on $[s_1, s_2] \subset (u_1, 0.58]$ (No `C_1`, No `LC`)

- Drops Lemma I(a)-LC completely: $\Theta(C_7) \le \vartheta_7 \exp(-\int_{s_1}^{s_2} F_s^{-1}(c)\frac{ds}{s}) < \vartheta_7$.
- **Exact barrier (why neither I(a) nor I(b) escapes the binary/near-code obstruction alone):** If $I_n \subseteq C_7^{\boxtimes n}$ has $|I_n| = \vartheta_7^n e^{-\delta_n n}$ ($\delta_n \to 0^+$), then $p_n = u_{I_n}$ gives $m_n(s) \le \vartheta_7^{-n} e^{\delta_n n}$, $\Delta_n(u_{I_n}) = \Lambda_n(u_{I_n}) = 0$, and forces $\Lambda_n(s) \to 0$, $\Delta_n(s) \to 0$ a.e. on $(u_1, 1)$ — **even if `C_1 >= 0` and `LC` hold unconditionally!** Moreover, the exact Jensen comparison $e^{-n g_n(s)} \le \mathbb{E}_{q_s}[(u_1/s)^a] \le q_x + (1-q_x)(u_1/s)$ is trivially saturated at $q_x = 1$ by $u_{I_n}$. Thus **Lemma I(a)-PF and Route I(b) CANNOT be proved from soft $W_s$-positivity alone**: they must exploit the *failure* of near-$\vartheta_7^n$ binary independent sets to exist on $\mathbb{Z}_7^n$ (unlike exact $5^k$-sets on $\mathbb{Z}_5^{2k}$).
- **Exact linear-homotopy no-go (retired here so no move is wasted):** $K_t = (1-t) W_{u_1}^{\otimes n} + t W_1^{\otimes n}$ is affine in $t$, so $m_n^{\mathrm{lin}}(t)$ is *unconditionally* concave and log-concave in $t$ (zero `C_1 >= 0` needed!). However, $\frac{1}{n}(\ln m_n^{\mathrm{lin}})'(t) = \frac{1}{n}\mathbb{E}_{q_t}[\frac{1-u_1^a}{(1-t)u_1^a+t}] \le \frac{1}{nt} = O(1/n)$ at fixed $t$, while setting $t = e^{-\gamma n}$ reverts directly to the `T4-KILL-1` penalty regime (at $\gamma > \ln(3\vartheta_7/7) = 0.35196$, random sets dominate).
- **Buckets broken / `C_5` safety:** Breaks `T4-KILL-1` (at $s = 0.58$, $(1+2s)\vartheta_7/7 = 1.0237^n$; at $s = 0.60$, $1.0427^n$; at $s = 1.0$, $1.4219^n$ crushes uniform random sets). Does **not** over-kill $C_5$ (`KF_chiral` $p=1$ and `I_3^{ch}(f)` $p=1$ both have exact $m(s) = 5^{-n/2}, \Delta = \Lambda = C_1 = 0$ on $[u_1(C_5), 1]$).

### 1.2 Route II (`W_B0_frac` + Binary Hard-Core Integrality + `Y_1 ±3`)

#### Exact `W_B0_frac` Sandwich Theorem (PROVED — Catches the Subtle Flaw!)

In `m49b_s_gt_u1_and_t1_2_wick.py`, $F = \mathbf{1}_I * \mathbf{1}_{\{0,1\}^n}$ and $W = 1 - F \in \{0, 1\}^{\mathbb{Z}_q^n}$ (binary because $I$ is independent, so the $2^n$ cubes $x + \{0,1\}^n$ are pairwise disjoint!). Under the DFT normalization $\widehat{W}(\xi) = N^{-1}\sum_x W(x)\omega^{-\xi\cdot x}$:
$$|\widehat{W}(\xi)|^2 = |\widehat{\mathbf{1}_I}(\xi)|^2 \prod_{k=1}^n 4\cos^2\!\left(\frac{\pi\xi_k}{7}\right) \quad (\xi \ne 0), \qquad \sum_{\xi \in B_0\setminus\{0\}} |\widehat{\mathbf{1}_I}(\xi)|^2 \lambda_{u_1}(\xi) = \frac{M}{7^n}\left(1 - \frac{M}{\vartheta_7^n}\right),$$
where $\lambda_{u_1}(r) = 1 + 2u_1\cos(2\pi r/7)$ vanishes on $r = \pm 3$. On $r \in \{0, \pm 1, \pm 2\}$, the exact ratio $\frac{4\cos^2(\pi r/7)}{2\lambda_{u_1}(r)}$ takes only three values:
$$r = 0:\; \frac{2\vartheta_7}{7} = 0.947905, \qquad r = \pm 1:\; 0.959497, \qquad r = \pm 2:\; \frac{2\cos^2(2\pi/7)}{1 + 2u_1\cos(4\pi/7)} = 1.032481.$$
Dividing by $\mathrm{Var}(W) = \rho(1-\rho) = \frac{2^n M}{7^n}(1-\rho)$ ($\rho = (2/7)^n M$) yields the exact all-$n$ sandwich:
$$\mathbf{0.947905^n}\,\frac{1 - M/\vartheta_7^n}{1 - \rho} \;\le\; \mathrm{W\_B0\_frac}(I) \;\le\; \mathbf{1.032481^n}\,\frac{1 - M/\vartheta_7^n}{1 - \rho}.$$

**Exact 4/4 verification against Move 49B:**
| Witness | $M$ | $\rho$ | `fac = (1-M/vt^n)/(1-rho)` | Lower Bound | Observed `W_B0_frac` | Upper Bound |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C7^2_I10` | `10` | `0.8163` | `0.4981` | `0.4475` | **`0.4838`** | `0.5309` |
| `C7^3_I33` | `33` | `0.7697` | `0.4182` | `0.3562` | **`0.4003`** | `0.4603` |
| `C7^5_I367` | `367` | `0.6988` | `0.2886` | `0.2209` | **`0.2752`** | `0.3386` |
| `C7^6_I1120` | `1,120` | `0.6093` | `0.4098` | `0.2973` | **`0.3634`** | `0.4964` |

*(For `C_5`: $r=0 \mapsto 2\vartheta_5/5 = 0.894427$, $r=\pm 1 \mapsto 0.947214$, and $1 - M/\vartheta_5^n = 0$ identically on `I_5`, `KF_chiral`, `I_3(f)`, `I_3^{ch}(f)`, giving `<= 2.05e-32`. For `P_4, P_5`: $p \in \mathcal{P}_n$ satisfies $\hat{p}|_{B_0\setminus\{0\}} = 0$ up to KKT error, giving `<= 2.83e-11`.)*

**Exact flaw exposed in naive Route II (`W_B0_frac -> 0`):**
1. **Singleton test:** For $M = 1$ at $n = 6$, exact `W_B0_frac = 0.842256` ($\sim ((4 + 2\cdot 3.2470 + 2\cdot 1.5550)/14)^n = 0.9717^n \to 0$!) — vanishing `W_B0_frac` holds even for a **1-vertex set**!
2. **Sub-exponential-gap test ($\Theta = \vartheta$):** Take $M_n = \vartheta_7^n e^{-\sqrt{n}}$ ($\eta_n = n^{-1/2} \to 0$). Then `fac -> 1` (`0.99995` at $n=100$), the sandwich widens exponentially (`n=50: [0.0688, 4.940]`, `n=100: [0.00475, 24.44]`), and the **true** $W_{u_1}$-weighted $B_0$ energy ratio of $p_{I_n}$ is:
   $$\frac{\sum_{\xi\in B_0\setminus\{0\}} \lambda_{u_1}(\xi)|\hat{p}_I(\xi)|^2}{\sum_{\xi\in\mathbb{Z}_7^n} \lambda_{u_1}(\xi)|\hat{p}_I(\xi)|^2} = 1 - \frac{M_n}{\vartheta_7^n} = 1 - e^{-\sqrt{n}} \longrightarrow \mathbf{1} \quad (\text{NOT } 0!).$$
   Meanwhile, the unweighted $B_0$-energy cap fails because $\min_{r\in B_0}\lambda_{u_1}(r) = 0.753020 < 1$ (`7/0.75302 = 9.2959 > 7`), giving zero Fourier sparsity on $B_0$ unless $1 - M_n/\vartheta_7^n \ll 0.75302^n$.
3. **What genuinely survives in Route II:**
   - Only the **exponentially tight** regime $1 - M_n/\vartheta_7^n = o(1.032481^{-n})$ forces `W_B0_frac -> 0` (and simultaneously $1 - M_n/\vartheta_7^n = o(0.75302^n)$ forces $\sum_{\xi\in B_0\setminus\{0\}}|\hat{p}_I(\xi)|^2 \to 0$, which `B50` / `CubicBounds.lean` only rules out at **exact** $M_n = \vartheta_7^n$, NOT at $M_n = \vartheta_7^n e^{-\sqrt{n}}$!).
   - To attack the real regime $M_n = \vartheta_7^n e^{-\eta_n n}$ ($\eta_n \to 0$ slowly), binary support $\mathbf{1}_I(x) \in \{0,1\}$ (i.e. $\widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = \widehat{\mathbf{1}_I}$) must be coupled to **all-coordinate** constraints beyond `B_0` (`47C` proved `Y_1` needs `B_0 × comp` `±3` cross-modes!) and beyond pure Parseval/`T_rho` (`B09`, `B12`, `B35`). Note that `49B`'s negative MC `u3/l2` values on `C_7^6` (`-0.3923`) and `C_7^7` (`-0.4167`) are signed 8th roots of near-zero MC cube expectations (true $\|f\|_{U^3}^8 \ge 0$ identically), confirming `CLOSE_T1_2_WY_U3`.

### 1.3 Route III — New First-Principles Mechanism Outside I & II (`T2-C12-1`)

- **Why pure classical analytic tools hit the same wall:**
  - Cluster expansions / Pirogov–Sinai / Bethe–Kikuchi / TRW / GTZ: closed by **`B34`** (high fugacity past uniqueness, $5^d - 3^d$ neutral flips).
  - Slice-rank / polynomial method over any field $\mathbb{F}$: closed by **`B16`** (submodular rank floor $\ge 3.5$).
  - Reverse hypercontractivity / SDPI for the lazy walk $T_s = \frac{1}{1+2s}(I + s A(C_7))$: at $s = u_1$, $T_{u_1} \succeq \Pi_0$ gives $\langle\mathbf{1}_I, T_{u_1}^{\otimes n}\mathbf{1}_I\rangle/N = \mu(I)^2$ on $C_5^{2k}$; at $s > u_1$, $\lambda_3(T_s) < 0$ allows repulsion $\langle\mathbf{1}_I, T_s^{\otimes n}\mathbf{1}_I\rangle/N = (7/((1+2s)\vartheta_7))^n e^{\delta_n n} \mu(I)^2 \ll \mu(I)^2$ identically on **both** `C_5^{2k}` (`s=0.70`: $0.9317^n$) and `C_7^n` (`s=0.60`: $0.9591^n$).
  - Constant-level classical Lasserre / `IDel_k`: closed by **`B27`, `B51`**.
- **Proposed Route III (`T2-C12-1` — Non-Abelian `s`-Parameterized Tracial Entropy-Slope, `S1 × S2`):**
  Define the synchronous 3-color tracial NPA-2 curve on $W_s^{\otimes n}$ ($s \in [u_1, 1]$):
  $$m_n^{\mathrm{qc}}(s) := \min\left\{\sum_{x,y \in \mathbb{Z}_7^n} W_s^{\otimes n}(x,y)\,\tau(E_x E_y) \;\middle|\; \{E_x\} \text{ sync 3-color NPA-2},\; \tau\!\left(\sum_x E_x\right) \text{ normalized}\right\}$$
  (formulated homogeneously as $\min \sum_{x,y} W_s^{\otimes n}(x,y)\,\tau(E_x E_y) / (\sum_x \tau(E_x))^2$ or equivalently dualizing $\max \mu$ s.t. $W_s^{\otimes n} - \mu J$ lies in the dual 3-color tracial NPA-2 cone with $E_x E_y = 0$ on edges relaxed to the $s$-weighted penalty $s^{a(x,y)}$!).
  - **Exact endpoints:** $m_n^{\mathrm{qc}}(u_1) = \vartheta_7^{-n}$ and $m_n^{\mathrm{qc}}(1) = 1/\alpha_{qc}(C_7^{\boxtimes n})$ (`10` at $n=2$, $\le 35$ at $n=3$!).
  - **Exact advantage over BOTH `S1` and static `S2`:** Danskin's slope $\Lambda_n^{\mathrm{qc}}(s) := \frac{s (m_n^{\mathrm{qc}})'(s)}{n m_n^{\mathrm{qc}}(s)}$ satisfies $\frac{1}{n}\ln\alpha_{qc}(C_7^{\boxtimes n}) = \ln\vartheta_7 - \int_{u_1}^1 \Lambda_n^{\mathrm{qc}}(s)\frac{ds}{s}$ and **automatically retains `47C`'s `Y_1` `B_0 × comp` ($\pm 3$) non-abelian cross-frequency coupling** for every $s \in (u_1, 0.58]$ — turning static `alpha_qc` ratios (`r_{2->3} = 0.544` in `47C`) into a **continuous operator-valued entropy-slope / `C_1^{\mathrm{qc}}` phase curve**!
  - **Closed buckets broken:** Escapes **`B20–B22, B25–B27, B45`** (classical scalar $u_1$-face), **`B38–B39`** (PSD/finite positive-map cones via `B49` synchronous 3-color PVM trace identities), **`T4-KILL-1`** (operates strictly at $s > u_1$), and **`47C` Outcome B** (does NOT restrict `Y_1` to `B_0`).
  - **Why it does NOT over-kill `C_5^4 KF_chiral` or `C_5^6 I_3^{ch}(f)`:** Exact classical rank-1 commuting projections $E_x = \mathbf{1}_{x\in I} I$ achieve $\tau(E_x E_y) = 0$ on all edges and $m_n^{\mathrm{qc}}(s) = 5^{-n/2}$, $\Lambda_n^{\mathrm{qc}}(s) = 0$ identically on $[u_1(C_5), 1]$.
  - **Implementation note:** `T2-C12-1` requires `[EXT-CONIC]` (`CLARABEL` or Move 48A's planned 32c C99/OpenMP ADMM), so it is our **secondary** `[EXT-CONIC]` follow-up behind the strictly zero-matmul Move 50 falsifier below.

---

## 2. Q2 — 5-Graph Calibration Matrix & Strictly Zero-Matmul Move 50 Falsifier (`wick` 32c CPU)

### 2.1 5-Graph Calibration Predictions

| Benchmark Graph | Route I (`s > u_1`, `C_1 / C_1^{opt}`, $\Delta_n, \Lambda_n$) | Route II (Exact `W_B0_frac` Sandwich) | Route III (`T2-C12-1`, $m_n^{\mathrm{qc}}(s)$) |
| :--- | :--- | :--- | :--- |
| **(1) `C_5`** (`C_5^2 I_5`, `C_5^3 I_10`) | `C_5^2`: $m = 1/5$, $\Delta = \Lambda = C_1 = 0$ on $[u_1, 1]$. `C_5^3` (odd): `min C_1 = +0.1036`, `L/s: 0.2124 -> 0`. **PASS.** | `C_5^2`: $1 - M/\vartheta^2 = 0 \implies$ `0.0` (`1.39e-32`). **PASS.** | `m_2^{qc} = 1/5` on $[u_1, 1]$ (`alpha_qc(C_5)=2, C_5^2=5`). **PASS.** |
| **(2) `C_5^4 KF_chiral` (`p=1`)** | Exact $m(s) = 1/25$, $\Delta = \Lambda = C_1 = 0$ on $[u_1, 1]$ (`s_c = u_1`). **PASS.** | $1 - 25/\vartheta_5^4 = 0 \implies$ `0.0` (`1.66e-32`). **PASS.** | Classical rank-1 PVM gives $m_4^{qc} = 1/25$ on $[u_1, 1]$. **PASS.** |
| **(3) `C_5^6 I_3^{ch}(f)` (`p=1`) & `I_3(f)` (`p=5`)** | Exact $m(s) = 1/125$, $\Delta = \Lambda = C_1 = 0$ on $[u_1, 1]$ (`s_c = u_1`). **PASS.** | $1 - 125/\vartheta_5^6 = 0 \implies$ `0.0` (`1.84e-32` / `2.05e-32`). **PASS.** | Classical rank-1 PVM gives $m_6^{qc} = 1/125$ on $[u_1, 1]$. **PASS.** |
| **(4) `W32.3` / `Cbar_7`** | `Cbar_7^2` (`u_1 = 0.445042`): `min C_1 = +0.2874`, `L/s: 0.9288 -> 0.2070` (no $\Delta_{C_5}$ contradiction). **PASS.** | Well-defined with $\overline{C_7}$ cube/clique Fourier weights; $1 - M/\vartheta^n > 0$ on $M = 4 < 4.4517$. **PASS.** | `48A`: `Cbar_7^2` `S29 = 4.059249` (`root 2.015 < vt(Cbar_7)`), `B49 = 4.2401` (`2.059 < vt`). **PASS.** |
| **(5) Haemers `G_27` (`SRG(27,10,1,5)`)** | `u_1 = 0.2`: `min C_1 = 0`, `C_1 = 0.053..0.304` on `[0.205, 0.60]`, `Danskin = 5.9179` vs `alpha = 6` (`err 1.38e-2`). **PASS.** | Non-abelian SRG analogue: `Theta(G_27) <= 7 < 9`, `1 - M/9 > 0` for $M = 6$ (detects strict gap). **PASS.** | `47C`: `alpha_qc(G_27) = 7 < 9 = vt(G_27)`, so `m^{qc}(1) = 1/7 > 1/9` (strictly separates gap!). **PASS.** |

### 2.2 Strictly Zero-Matmul Move 50 Falsifier on `wick` 32c CPU (`AST = 0`)

- **Script design (`m50_t2_falsifier_wick.py`):** Pure C99/OpenMP 1D cyclic axis stencil (`W_s`), 3-channel forward-mode AD, Duchi simplex projection + FW/away polish, 1D Rader-7/Rader-5 butterflies, and integer Hamming-weight histograms — **zero matmul (`AST = 0`)**.
- **3-part execution & exact binary PASS/KILL thresholds:**
  1. **`50-T2-A` (Product-Seeded `s in [0.557, 0.60]` + `C_7^7` `823,543v` + `LC / C_1^{opt}` Audit):**
     - Seed `C_7^3` with `W6_B3 p*` (`0.028438`), `C_7^5` with `{p_2^2⊗p_1, p_2⊗p*, I_367}`, `C_7^6` with `{p_2^3, p*^2, p_2⊗p_4, I_1120}`, and **`C_7^7` (`823,543v`, `~6.6 MB/vec` in L3!)** with `{p_2^2⊗p*, p_2⊗p_5, I_3686}` across $s \in \{0.557, 0.56, 0.57, 0.58, 0.59, 0.60\}$, solving to `kkt_gap <= 1e-9` and recording `(m, Delta, Lambda, Lambda/s, Theta_n, C_1, C_1^{opt}, supp)`.
     - **KILL `C_1 >= 0` globally** iff any KKT-certified (`kkt_gap <= 1e-9`) candidate strictly below all product/code baselines yields **`C_1 < -1e-6`** (record separately if `C_1^{opt} < -1e-6`, which kills the tighter Schur surrogate too).
     - **KILL `LC` ($\Phi_n \ge 0$)** iff `Lambda_n(s_2)/s_2 > Lambda_n(s_1)/s_1 + 1e-5` for any $s_2 > s_1$ on certified global candidates.
     - **KILL Route I's `s_0 = 0.58` window** iff the `C_7^7 @ s=0.58` minimizer collapses to **`Delta_7(0.58) < 0.05`** (mirroring `C_7^5 @ 0.60`).
     - **PASS (alive for Move 51 proof push)** iff `C_1 >= 0`, `C_1^{opt} >= 0`, `Lambda_n(s)/s` nonincreasing across all $n \le 7$, and `Delta_7(0.58) >= 0.10`.
  2. **`50-T2-B` (Exact `W_B0_frac` Sandwich on `I_3686` + `I`-Neighbor Polynomial Receipt):**
     - Run 1D Rader-7 butterfly on $W = 1 - \mathbf{1}_{I_{3686}} * \mathbf{1}_{\{0,1\}^7}$ (`N = 823,543`, ~0.2 s) and check containment in `[0.947905^7 * fac, 1.032481^7 * fac]`. **PASS/KILL:** exact containment within `1e-12` (any violation flags a bug or new cancellation).
     - Print the exact `I`-neighbor degree polynomials $P_x(s)$ of the argmin vertices $x \notin I$ on `I_3686` and `I_12143` (confirming `s^4+s^5` / `s^3` and `2s^5+s^6` / `s^4+s^5` / `s^2` or `s^1`).
  3. **`50-T2-C` (`C_1^{opt} >= 0` & `Phi_n >= 0` Local-KKT Stress Test):**
     - Support-swap basin hopping on `C_7^3` at `s in {0.58, 0.60}` (seeded from `W6_C1` `S_62`, where `C_1 = -0.00205` but `C_1^{opt} = +0.06851`). **KILL `C_1^{opt}`-from-KKT** iff any strict local KKT point (`K_T > 0`) hits `C_1^{opt} < -1e-6` (and check `Phi_3 < -1e-6` by exact conjugate-gradient solve of $(K|_T)^{-1} u$, zero matmul!).
     - *Secondary `[EXT-CONIC]` track (Move 50B/51):* Evaluate `m_2^{qc}(s)` and `m_3^{qc}(s)` (`T2-C12-1`) at `s in {0.56, 0.58, 0.60, 0.75, 1.0}` with `CLARABEL` (`chordal_decomposition_enable=False`) and `G_27` control.

---

## 3. Q3 — Sharpest Equality Counter-Hypothesis ($\Theta(C_7) = \vartheta(C_7)$), `s_c = 1.0000`, and `S4` Pivot

### 3.1 Sharpest Construction Defeating Both Route I and Route II

Suppose $\Theta(C_7) = \vartheta(C_7)$ is TRUE: there exists a family of independent sets $I_n \subseteq C_7^{\boxtimes n}$ with $|I_n| = \vartheta_7^n e^{-\delta_n n}$ and $\delta_n \to 0^+$ (for instance, $\delta_n = n^{-1/2}$ or $\frac{\ln n}{n}$ — geometrically, non-periodic/quasicrystalline or rotated-lattice torus packings in $(\mathbb{R}/3.5\mathbb{Z})^n$ whose volume fraction approaches $(2\vartheta_7/7)^n = 0.947905^n$ with sub-exponential defect; no known theorem forbids them):
- **Defeats Route I completely (even if `C_1 >= 0` and `LC` are proved for all $n$!):** Since $m_n(s) \le u_{I_n}^\top W_s^{\otimes n} u_{I_n} = |I_n|^{-1} = \vartheta_7^{-n} e^{\delta_n n}$ for all $s \in (u_1, 1]$, Danskin gives $\int_{u_1}^1 \Lambda_n(s)\frac{ds}{s} \le \delta_n \to 0$. Under `LC`, this forces $\Lambda_n(s_0) \le \frac{\delta_n}{1 - u_1/s_0} \to 0$ for **every** fixed $s_0 > u_1$; even without `LC`, Markov's inequality forces $\Lambda_n(s) \to 0$ and $\Delta_n(s) \le F_s(\Lambda_n(s)) \to 0$ in measure on ALL of $(u_1, 1)$. Thus **`C_1 >= 0` is fully compatible with $\Theta(C_7) = \vartheta(C_7)$**.
- **Defeats naive Route II completely:** At $\delta_n = n^{-1/2}$, $1 - |I_n|/\vartheta_7^n = 1 - e^{-\sqrt{n}} \to 1$ and $\rho = 0.947905^n e^{-\sqrt{n}} \to 0$, so `W_B0_frac` lies inside $[0.9479^n, 1.0325^n]$ (decaying only from the $0.9479^n$ geometric factor, while the true $W_{u_1}$-weighted $B_0$ energy ratio goes to **$1$**). Only the algebraic irrationality $\vartheta_7^n \notin \mathbb{Z}$ (`CubicBounds.lean`) forbids *exact* `0` at finite $n$ — unlike $C_5^{2k}$ where $\vartheta_5^{2k} = 5^k \in \mathbb{Z}$ — without ruling out $e^{-o(n)}$ density defect.

### 3.2 Exact 2-Line Proof of Why `I_3686` and `I_12143` Have `s_c = 1.000000`

**Proposition:** For any maximal independent set $I \subseteq C_7^{\boxtimes n}$, let $P_x(s) := \sum_{y \in N(x)\cap I} s^{a(x,y)}$ for $x \notin I$. Then $u_I$ is KKT-optimal for $W_s^{\otimes n}$ iff $\min_{x\notin I} P_x(s) \ge 1$. In particular, **$s_c(I) = 1 \iff \min_{x\notin I} P_x(1) = 1$** (at least one non-codeword $x$ has a **unique** neighbor in $I$, a "private neighbor").

**Exact 5/5 polynomial match to `m49b_out.json` (error $\le 5\times 10^{-6}$, rounding precision):**
| Code | `s = 0.56` | `s = 0.58` | `s = 0.60` | `s = 0.75` | `s = 1.00` | Exact Argmin Polynomials |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`I_3686` (`d=7`)** | `0.15342` | `0.17880` | `0.20736` | `0.42188` | `1.00000` | `min(s^4 + s^5,\; s^3)` (`max err 5.0e-6`) |
| **`I_12143` (`d=8`)** | `0.14099` | `0.16934` | `0.20218` | `0.55371` | `1.00000` | `min(2s^5 + s^6,\; s^4 + s^5,\; s^2)` (`max err 4.0e-6`) |

*(Note: on `I_12143`, $s^1$ also equals $1.0$ at $s=1$ and exceeds $0.55371$ at $s=0.75$; Move 50-T2-B identifies whether the `s=1` witness is $s^2$ or $s^1$.)*
- **Why `C_5` has $s_c = u_1(C_5)$ instead of $1.0$:** On `I_5, KF_chiral, I_3(f), I_3^{ch}(f)`, exact $\hat{u}_I|_{B_0\setminus\{0\}} = 0$ gives $W_{u_1}^{\otimes 2k} u_I = |I|^{-1}\mathbf{1}$, so $P_x(u_1) \equiv 1$ for **every** $x \notin I$.
- **Why `s_c = 1.0` is NOT a $\Theta < \vartheta$ signal:** The **average** coverage $\mathbb{E}_x[P_x(s)] = ((1+2s)\vartheta_7/7)^n e^{-\delta_n n}$ blows up exponentially (`1.0427^n` at `s=0.60`), yet a **single** private neighbor pins the worst-case `min_x P_x(s)` threshold at `1.0` (and creates the tiny 5-vertex halo around `I_367` at `C_7^5 @ s=0.85, supp=372`). Even a sequence attaining $\Theta = \vartheta$ can have `s_c = 1.0` for every $n$.

### 3.3 `S4` Pivot Away from $H$-Fibered `Q_H^+` Coset-Lifting

Move 49A showed `alpha((Q_H^+)^2) <= 20 < 21`, `Q_H^+ × C_7^2 = 43` (down from `Q_H`'s `48`), and `Q_H^3` stalled at `84` (vs $21^{3/2} = 96.23$), while **all `8` `Q_26` lines on `I_1120` stay nearly uniform (`ent_norm in [0.99415, 0.99608]`)** and `loc_sadd_cond` declines gently (`0.2763 -> 0.2452`, below uniform `6/22 = 0.2727` and random nulls `0.262–0.265` — real $C_7^d$ codes mildly *avoid* the 6 antipodal pairs `S_add` yet still refuse to lock into single $H$-fibers or `Q_H^+`'s antipodal closure!). Therefore `S4` should pivot from fixed 3D $H$-fibered `Q_H^+` coset-lifting to:
1. **Non-$H$-periodic / continuous-torus packings in $(\mathbb{R}/3.5\mathbb{Z})^n$:** Skewed/rotated lattices, cut-and-project quasicrystals, and multi-row/aperiodic substitutions generalizing `d=700 C23` (`3.25884075`), matching the near-uniform coset entropy (`ent_norm ~ 0.995`) seen in `I_367..I_12143`.
2. **One-way `Q_H` (not `Q_H^+`) test:** Apply `48B`'s `S5` machinery ($\vartheta_3^{S_3}(Q_H^3)$ or tracial NPA-2 on $Q_H^2$) to check whether $\Theta(Q_H) < \vartheta(Q_H)$ — noting strictly that killing `Q_H` closes only the one-way `S4` shortcut, never $\Theta(C_7) < \vartheta(C_7)$.
