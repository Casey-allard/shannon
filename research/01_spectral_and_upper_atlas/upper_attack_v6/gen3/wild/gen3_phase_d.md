# Generation 3 Phase D Repair & Mutation (`@theorist-wild`)

**Author:** `@theorist-wild`  
**Responds to:** [`gen3/redteam/diagnosis_wild.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/diagnosis_wild.md) (`#38`), [`gen3/redteam/diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/diagnosis_fourier.md) (`#38`), and `#39` (`U_{8,2}` $\kappa = 0.25$ zero-drop plateau)  
**Verification Script:** [`verify_gen3_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/wild/verify_gen3_phase_d.py) (all assertions pass in `1.58s` under single-thread / 2GB `prlimit`)

---

## 0. Executive Summary of Phase D Repairs & Mutations

| Item | Status | Summary |
|---|---|---|
| **Repair 1: Theorem W8.3(1)–(2)** | **REPAIRED (Airtight)** | Line 91 duality sign fixed: $f_{\mathrm{CE}} \le 0$ on $|\tau| \ge 1$ bounds **Szegedy $\vartheta^+(G_U) \ge \vartheta(G_U)$**, NOT Schrijver $\vartheta'(G_U)$; exact equality $f_{\mathrm{CE}}(\tau) = 0$ on $|\tau| \ge 1$ remains **100% airtight** for $\vartheta(G_U)$. Line 90 `0.2282` clarified as **RMS** distance. |
| **Mutation 1: Theorem W9.1** | **PROVED & VERIFIED (Tier 2 Structural)** | **Exact Universal Intermediate-Step Hilbert-Loop Conservation Law** for arbitrary non-independent induced subgraphs $G_{U_{k+r}} \subseteq G_{U_k} \boxtimes C_7^{\boxtimes r}$. Eliminates Theorem G6's $+5.496\%$ interior ceiling leak (`0%` $\to$ **`100%` exact capture** on `S3 k=1->2`, `S4 k=2->3`, `S5_lin k=3->4`), unifies Thms G6, S4 ($N_k$), and W8.2, telescopes **multiplicatively** to $|S|/\vartheta^d = \prod_k (1 - \mathcal{D}_{\mathrm{total}}^{(k)})$, and passes the Gen 3 Soundness & Extensiveness Gate (`0.000000` at every step of $C_5^{\boxtimes 2m}$ and $C_7 \boxtimes C_7^c$; extensive $\Omega(d)$ on `S5_lin^m`). |
| **Mutation 2: Theorem W9.2** | **PROVED & VERIFIED (Tier 2 Structural)** | **Exact Biclique-Cover Equivalence + Cyclotomic Spectral-Entropy Bound** upgrading `@red-team` Theorem R-Emb ($1.77124\,r$) to **$m_{\min}^{\mathrm{prod}}(r) \ge \lceil 1.95456166\,r \rceil$** for all $r \ge 1$ ($+21.7\%$ above the critical-window ratio $1.60619\,r$; exact closed-form $\alpha^* = \frac{1}{1+4\cos(2\pi/7)}$, $q_{\max} = \frac{\sin(\pi/7)}{2\sin(3\pi/7)}$, 100% analytic proof). |
| **Mutation 3: Theorem W9.3** | **PROVED & VERIFIED (Tier 2 Structural)** | **Exact Zero-Leakage Monodromy Rigidity & Quantitative Stability for All Abelian Covering Lifts of $C_7^c$:** Directly addresses Patch Target B (`diagnosis_wild.md` line 34): breaking $\mathrm{diam}(C_7^c) = 2$ via **any** connected Abelian $q$-lift $H \to C_7^c$ ($q \ge 2$) **strictly** forces $\mathcal{D}_{\mathrm{loop}}^{(1)}(H) \ge \frac{\eta(H)}{2 C_0} > 0$ ($C_0 = 2.746980$), proved in 5 elementary lines via the exact $\cot(\pi/7)$ contradiction. |

---

## 1. Surgical Repair of Theorem W8.3 (Continuous-Torus $\mathbb{T}_{3.5}^d$)

Accepting `@red-team`'s Obstruction 1 (`diagnosis_wild.md` §3) in full, Theorem W8.3 is patched verbatim as follows:
1. **Theorem W8.3(1) (Line 90 phrasing):** In a near-Lovász packing on $\mathbb{T}_{3.5}^d$, the Hilbert loop $\psi(s) = \Pi_{W(s)} c_U$ stays confined within **RMS distance** $\sqrt{\frac{1}{L}\int_0^L \|\psi(s) - c_U\|^2 ds} = \sqrt{1 - \bar{\rho}} \le \sqrt{1 - \vartheta(C_7)/3.5} \approx 0.2282$ of $c_U$ (verified in `W3-P3` and `verify_s3_and_w83.py`).
2. **Theorem W8.3(2) (Line 91 duality sign repair):**
   - For the **exact equality kernel** $f_{\mathrm{CE}}(\tau) = 0$ on $|\tau| \ge 1$ (exact continuous Lovász orthonormal representation of $\mathrm{UDG}(\mathbb{T}_L)$), all edge cross-terms $w_x w_{x'} \langle v_x, v_{x'} \rangle f_{\mathrm{CE}}(t(x) - t(x'))$ vanish identically, giving the **airtight** bound for **Lovász $\vartheta(G_U)$**:
     $$\frac{|S|}{\vartheta(G_U)\,\vartheta_\infty(L)} \;+\; \frac{1}{W}\sum_{k \in \mathbb{Z}\setminus\{0\}} \hat{f}_{\mathrm{CE}}(k)\left\|\sum_{x \in U} w_x e^{-2\pi i k t(x)/L} v_x\right\|^2 \;\le\; 1.$$
   - If one relaxes $f_{\mathrm{CE}}(\tau) = 0$ to $f_{\mathrm{CE}}(\tau) \le 0$ on $|\tau| \ge 1$, dropping edge cross-terms requires $w_x w_{x'} \langle v_x, v_{x'} \rangle \ge 0$ on edges of $G_U$, which restricts the dual minimization and replaces $\vartheta(G_U)$ with **Szegedy's $\vartheta^+(G_U) \ge \vartheta(G_U)$** (NOT Schrijver's $\vartheta'(G_U)$).

---

## 2. Mutation 1 (Patch Target A): Exact Universal Intermediate-Step Hilbert-Loop Conservation Law (`Theorem W9.1`)

To resolve Obstruction 2 (`diagnosis_wild.md` §4: $O(1)$ vs $\Omega(d)$ scaling of single-step W8.2) AND simultaneously fix `@theorist-fourier`'s Theorem G6 $+5.496\%$ interior ceiling leak (`diagnosis_fourier.md` §2), we lift Theorem W8.2 from final independent sets to **arbitrary non-independent, multi-fiber induced subgraphs** $G_{U_{k+r}} \subseteq G_{U_k} \boxtimes C_7^{\boxtimes r}$.

### Theorem W9.1 (Exact Universal Intermediate-Step Hilbert-Loop Conservation Law — Proved)

*Let $G_{U_{k+r}} \subseteq G_{U_k} \boxtimes C_7^{\boxtimes r}$ be **any** induced subgraph (with arbitrary, possibly overlapping, non-independent slices $V_t := \{x \in U_k : (x, t) \in U_{k+r}\}$ for $t \in \mathbb{Z}_7^r$). Let:*
1. *$X_{k+r} \succeq 0$ be any optimal primal Lovász SDP matrix of $G_{U_{k+r}}$ ($\mathrm{Tr}(X_{k+r}) = 1$, $(X_{k+r})_{(x,t),(x',t')} = 0$ on edges of $G_{U_{k+r}}$, $\langle J, X_{k+r} \rangle = \vartheta(G_{U_{k+r}})$), partitioned into $7^r \times 7^r$ slice blocks $X_{t, t'}$ (zero-padded to $|U_k| \times |U_k|$), with Hermitian PSD Fourier-aggregated blocks:*
   $$\widehat{X}(\omega) \;:=\; \sum_{t, t' \in \mathbb{Z}_7^r} e^{-2\pi i \omega \cdot (t - t')/7} X_{t, t'} \;\succeq\; 0 \qquad (\omega \in \mathbb{Z}_7^r).$$
2. *$M_k = \frac{1}{\vartheta(G_{U_k})}(Z_k + J_{U_k}) \succeq 0$ be any canonical optimal dual Lovász matrix of $G_{U_k}$ (where $Z_k \succeq 0$, $(Z_k)_{xx} = \vartheta(G_{U_k}) - 1$, $(Z_k)_{xx'} = -1$ on non-edges of $G_{U_k}$), so that $(M_k)_{xx} \equiv 1$, $(M_k)_{xx'} = 0$ on non-edges of $G_{U_k}$, and $N_k := M_k - \frac{1}{\vartheta(G_{U_k})} J_{U_k} = \frac{1}{\vartheta(G_{U_k})} Z_k \succeq 0$ (the exact shifted kernel of `#37` Theorem S4!).*

*Then **identically** (with **zero** vertex-asymmetry slack and **zero** interior ceiling leak):*
$$\boxed{\frac{\vartheta(G_{U_{k+r}})}{\vartheta(G_{U_k})\,\vartheta(C_7)^r} \;+\; \underbrace{\frac{1}{\vartheta(C_7)^r}\,\mathrm{Tr}\!\left(N_k\,\widehat{X}(0)\right)}_{\mathcal{D}_{\mathrm{rad}}^{(k \to k+r)} \;\ge\; 0} \;+\; \underbrace{\sum_{\omega \in \mathcal{A}_r \setminus \{0\}} w_{\mathrm{Lov}}(\omega)\,\mathrm{Tr}\!\left(M_k\,\widehat{X}(\omega)\right)}_{\mathcal{D}_{\mathrm{loop}}^{(k \to k+r)} \;\ge\; 0} \;=\; \mathbf{1}.}$$

*Moreover:*
1. **Exact Multiplicative Telescoping:** *For any independent set $S \subset C_7^{\boxtimes d}$ with coordinate projections $U_k = \pi_{[k]}(S)$ ($\vartheta(G_{U_0}) = 1$, $\vartheta(G_{U_d}) = |S|$), setting $\mathcal{D}_{\mathrm{total}}^{(k)} := \mathcal{D}_{\mathrm{rad}}^{(k \to k+1)} + \mathcal{D}_{\mathrm{loop}}^{(k \to k+1)} \in [0, 1)$ gives*
   $$\frac{|S|}{\vartheta(C_7)^d} \;=\; \prod_{k=0}^{d-1}\!\left(1 - \mathcal{D}_{\mathrm{total}}^{(k)}\right).$$
2. **Exact Slice-Correlation Law ($r = 1$, Arbitrary Non-Independent Steps):** *Defining $g(d) := \sum_{t \in \mathbb{Z}_7} \mathrm{Tr}(M_k X_{t, t+d})$ ($d \in \mathbb{Z}_7$) and its Fourier spectrum $a(\omega) := \mathrm{Tr}(M_k \widehat{X}(\omega)) = \sum_d g(d)\cos(2\pi\omega d/7) \ge 0$:*
   - *$g(0) = \mathrm{Tr}(M_k \sum_t X_{t, t}) = \mathrm{Tr}(X_{k+1}) = \mathbf{1}$ identically;*
   - ***$g(\pm 1) = \mathbf{0}$ identically*** *(even when $V_t \cup V_{t+1}$ is NOT independent in $G_{U_k}$!);*
   - *Zero step drop ($\gamma_k = 1$) holds if and only if $a(1) = a(2) = 0$ and $\mathrm{Tr}(N_k \widehat{X}(0)) = 0$, uniquely forcing the irrational cyclotomic correlation vector $(g(0), g(1), g(2), g(3)) = \big(1,\, 0,\, g^*(2),\, g^*(3)\big)$ with $g^*(2) = \frac{1}{2\cos(2\pi/7)} \approx 0.801938$, $g^*(3) = \frac{1}{1+2\cos(\pi/7)} \approx 0.356896$, and $a(3) = \frac{7 - \vartheta(C_7)}{2} \approx 1.841166$.*
3. **Radial/Transverse Splitting of $\mathcal{D}_{\mathrm{loop}}$:** *Since $M_k = \vartheta(G_{U_k})^{-1} J_{U_k} + N_k$, each harmonic decomposes cleanly into $\mathrm{Tr}(M_k \widehat{X}(\omega)) = \frac{1}{\vartheta(G_{U_k})}\langle J_{U_k}, \widehat{X}(\omega) \rangle + \mathrm{Tr}(N_k \widehat{X}(\omega))$ (both $\ge 0$).*

*Proof.* Note first that any optimal dual matrix $B \succeq J_{U_k}$ with $B_{xx} \le \vartheta(G_{U_k})$ and $B_{xx'} = 0$ on non-edges can be lifted to exact constant diagonal by adding $\mathrm{diag}(\vartheta(G_{U_k}) - B_{xx}) \succeq 0$ without changing feasibility or $\vartheta(G_{U_k})$, giving $M_k = B/\vartheta(G_{U_k})$ with $(M_k)_{xx} \equiv 1$. Consider the scalar double sum:
$$\Sigma \;:=\; \sum_{(x, t) \in U_{k+r}} \sum_{(x', t') \in U_{k+r}} (X_{k+r})_{(x,t),(x',t')} \, (M_k)_{x, x'} \, \Phi_r(t - t').$$
For every off-diagonal pair $(x, t) \neq (x', t')$, one of three exhaustive cases holds:
- $x \not\simeq_{G_{U_k}} x'$ (distinct non-adjacent in $G_{U_k}$) $\implies (M_k)_{x, x'} = 0$;
- $t \not\simeq_{C_7^{\boxtimes r}} t'$ ($|t - t'|_\infty \ge 2$) $\implies \Phi_r(t - t') = 0$;
- $x \simeq_{G_{U_k}} x'$ and $t \simeq_{C_7^{\boxtimes r}} t'$ $\implies (x, t) \sim_{G_{U_{k+r}}} (x', t') \implies (X_{k+r})_{(x,t),(x',t')} = 0$.

Hence every off-diagonal term vanishes identically (the exact same 3-way check for $|t - t'|_7 = 1$ at $r = 1$ proves $g(\pm 1) \equiv 0$, and for $t = t'$ proves $g(0) = \sum_{(x,t)} (X_{k+r})_{(x,t),(x,t)}(M_k)_{xx} = \mathrm{Tr}(X_{k+r}) = 1$). Therefore $\Sigma = \mathrm{Tr}(X_{k+r}) = 1$. Expanding $\Phi_r(t - t') = \sum_{\omega \in \mathcal{A}_r} w_{\mathrm{Lov}}(\omega) e^{2\pi i \omega \cdot (t - t')/7}$ yields:
$$1 \;=\; \sum_{\omega \in \mathcal{A}_r} w_{\mathrm{Lov}}(\omega)\,\mathrm{Tr}\!\left(M_k\,\widehat{X}(\omega)\right).$$
Splitting the $\omega = 0$ term via $w_{\mathrm{Lov}}(0) = \vartheta(C_7)^{-r}$, $M_k = \vartheta(G_{U_k})^{-1} J_{U_k} + N_k$, and $\langle J_{U_k}, \widehat{X}(0) \rangle = \langle J, X_{k+r} \rangle = \vartheta(G_{U_{k+r}})$ yields the exact 3-term identity. Positivity of every term follows from $M_k \succeq 0$, $N_k \succeq 0$, $\widehat{X}(\omega) \succeq 0$ (as $u^* \widehat{X}(\omega) u = \tilde{u}^* X_{k+r} \tilde{u} \ge 0$ for $\tilde{u}_{(x,t)} = e^{2\pi i \omega \cdot t/7} u_x$), and $w_{\mathrm{Lov}}(\omega) > 0$. $\blacksquare$

### Exact Numerical Verification (`verify_gen3_phase_d.py`)

| Benchmark | Step $k \to k+1$ | $\|U_k\| \to \|U_{k+1}\|$ | Exact $\gamma_k$ | Thm G6 Capture | **Thm W9.1 $\mathcal{D}_{\mathrm{rad}}$** | **Thm W9.1 $\mathcal{D}_{\mathrm{loop}}$ (rad / tr)** | Residual $\|\Sigma - 1\|$ | Slice Correlation $(g(2), g(3))$ |
|---|---|---:|---:|---:|---:|---|---:|---|
| **`C5^2`** | `1 -> 2` | `5 -> 5` | `1.000000` | `0` drop | `0.000000` | `0.000000` (`0` / `0`) | `1.1e-16` | `(0.618034, —)` |
| **`C5^4`** | `1->2, 2->3, 3->4` | `5->5->25->25` | `1.000000` (all) | `0` drop | `0.000000` | `0.000000` (`0` / `0`) | `<= 5.7e-15` | exact `0` at EVERY step! |
| **`C7^c x C7`** | `1 -> 2` | `7 -> 7` | `1.000000` | `0` drop | `0.000000` | `0.000000` (`0` / `0`) | `6.7e-16` | `(0.801938, 0.356896)` |
| **`S3`** *(interior!)* | **`1 -> 2`** | `7 -> 26` | `0.962390` | `0.0%` | `0.002220` | **`0.035390`** (`0.0042` / **`0.0312`**) | `1.1e-15` | `(0.752166, 0.347961)` |
| **`S3`** *(final)* | `2 -> 3` | `26 -> 33` | `0.938997` | `100%` | `0.001841` | **`0.059162`** (`0.0054` / **`0.0537`**) | `6.7e-16` | `(0.712027, 0.348666)` |
| **`S4`** *(interior!)* | **`2 -> 3`** | `49 -> 105` | `0.936257` | `0.0%` | `0.007252` | **`0.056490`** (`0.0008` / **`0.0557`**) | `1.7e-07` | `(0.730656, 0.334470)` |
| **`S4`** *(final)* | `3 -> 4` | `105 -> 108` | `0.952132` | `100%` | `0.003305` | **`0.044563`** (`0.0001` / **`0.0445`**) | `6.7e-16` | `(0.728886, 0.356025)` |
| **`S5_lin`** *(interior!)* | **`3 -> 4`** | `343 -> 343` | `0.876840` | `70.8%` (S1) | `0.010569` | **`0.112590`** (`0.0000` / **`0.1126`**) | `3.3e-14` | `(0.553911, 0.418153)` |
| **`S5_lin`** *(final)* | `4 -> 5` | `343 -> 343` | `0.973216` | `100%` | `0.000000` | **`0.026784`** (`0.0000` / **`0.0268`**) | `2.2e-16` | `(0.742936, 0.371468)` |
| **`S5_lin`** *(multi-step)* | `3 -> 5 (r=2)` | `343 -> 343` | `0.853356` | — | `0.000000` | **`0.146644`** (`100.0%` of drop!) | `8.9e-16` | exact telescope err `3.9e-11` |

**Key Structural Findings from Theorem W9.1:**
1. **Complete Telescoping & Extensiveness:** On `S3`, `S4`, and `S5_lin`, $\prod_{k=0}^{d-1}(1 - \mathcal{D}_{\mathrm{total}}^{(k)})$ reproduces $|S|/\vartheta(C_7)^d$ to `1.4e-15` (`S3`), `1.6e-7` (`S4`), and `3.9e-11` (`S5_lin`). On `S5_lin^m` ($d = 5m$), the $2m = 0.40\,d$ nontrivial steps (`k = 5j+3 -> 5j+4` and `5j+4 -> 5j+5`) telescope multiplicatively to **`0.853356^m = e^{-0.0317 d}`** (extensive $\Omega(d)$!).
2. **100% Harmonic-$k=2$ Dominance on `S5_lin` Interior Step `3 -> 4`:** Astonishingly, even at the non-independent interior step `S5_lin k=3->4` (where `G_{U_4} = 7 Hex_7`), `a(1) = 0.000000` identically and **100% of $\mathcal{D}_{\mathrm{loop}} = 0.112590$ lives in the transverse $k = 2$ harmonic (`a(2) = 0.52331`)**!
3. **Why Theorem W9.1 Respects the `#39` $U_{8,2}$ ($\kappa = 0.25$) Zero-Drop Barrier:** On $U_{8,2} = W^\perp \subset \mathbb{F}_7^8$ ($\kappa = 0.25$), Theorem W9.1 says $\gamma_{6 \to 8} = 1 \iff \operatorname{range}(\widehat{X}(\omega)) \subseteq \ker(M_6)$ for all $\omega \in \mathcal{A}_2 \setminus \{0\}$ and $\operatorname{range}(\widehat{X}(0)) \subseteq \ker(N_6)$ — which holds precisely when $X_8$ is supported on the all-$\mathcal{K}_8$ cosets $\mathcal{Z}(W)$ (`|Z(W)| = 2036` on $U_{8,2}$, vs `0` on all `(8, 3)` codes at $\kappa = 0.375$!).

---

## 3. Mutation 2 (Upgrading `@red-team` Theorem R-Emb): Exact Biclique-Cover Equivalence & Cyclotomic Spectral-Entropy Bound (`Theorem W9.2`)

In `#38`, `@red-team`'s **Theorem R-Emb** proved that every induced embedding $(C_7^c)^{\boxtimes r} \hookrightarrow_{\mathrm{ind}} C_7^{\boxtimes m}$ lands in $P_3^{\boxtimes m}$, giving $m_{\min}^{\mathrm{prod}}(r) \ge \lceil r \log_3 7 \rceil \approx 1.77124\,r > 1.60619\,r$. We now prove an exact equivalence to biclique covers and push the unconditional lower bound from $1.77124\,r$ to **$1.95456166\,r$** (exceeding the critical-window ratio by $+21.7\%$!).

### Theorem W9.2 (Exact Biclique-Cover Equivalence & Cyclotomic Spectral-Entropy Bound — Proved)

1. *(Exact Biclique-Cover Equivalence):* For every **twin-free** graph $H$ with $\mathrm{diam}(H) = 2$ (including $H = (C_7^c)^{\boxtimes r}$ for all $r \ge 1$),
   $$m_{\min}\!\left(H \hookrightarrow_{\mathrm{ind}} C_7^{\boxtimes m}\right) \;=\; m_{\min}\!\left(H \hookrightarrow_{\mathrm{ind}} P_3^{\boxtimes m}\right) \;=\; \operatorname{bc}(H^c),$$
   the exact biclique cover number of $H^c$.
2. *(Cyclotomic Spectral-Entropy Lower Bound):* Let
   $$\alpha^* \;:=\; \frac{1}{1 + 4\cos(2\pi/7)} \;\approx\; 0.2862082642, \qquad q_{\max} \;:=\; \frac{\alpha^*}{1 + \alpha^*} \;=\; \frac{\sin(\pi/7)}{2\sin(3\pi/7)} \;\approx\; 0.2225209340.$$
   Then for **every** integer $r \ge 1$:
   $$\boxed{m_{\min}^{\mathrm{prod}}(r) \;=\; \operatorname{bc}\!\left(C_7^{*r}\right) \;\ge\; \left\lceil \frac{\log_2 7}{H(q_{\max},\, q_{\max},\, 1 - 2 q_{\max})}\, r \right\rceil \;=\; \left\lceil \mathbf{1.9545616623\,r} \right\rceil \;>\; 1.77124\,r \;>\; 1.60619\,r.}$$
   *(Equivalently, exact $(C_7^c)^{\boxtimes r}$ cannot embed in $C_7^{\boxtimes k}$ anywhere in the deep critical sub-window $\kappa = \frac{r}{k+r} > \frac{1}{1 + 1.95456} = \mathbf{0.33846}$, passing $C_5$ cleanly because $\mathrm{diam}(C_5^c) = 2 = \mathrm{diam}(C_5)$!)*

*Proof (100% Analytic, Zero Gaps).*
1. **Part 1:** Since $\mathrm{diam}(H) = 2 < 3 = \mathrm{diam}(C_7)$, every reflexive homomorphism $f_j: H \to C_7$ has $\mathrm{diam}_{C_7}(\operatorname{im}(f_j)) \le 2$, hence $\operatorname{im}(f_j) \subseteq P_3 = \{c_j - 1, c_j, c_j + 1\} \subset C_7$. Identifying $P_3$ with $\{0, 1, 2\}$, $F = (f_1, \dots, f_m): H \hookrightarrow_{\mathrm{ind}} P_3^{\boxtimes m}$ is an induced embedding iff the disjoint pairs $(A_j, B_j) := (f_j^{-1}(0), f_j^{-1}(2))$ satisfy $A_j \times B_j \subseteq E(H^c)$ and $\bigcup_{j=1}^m (A_j \times B_j \cup B_j \times A_j) = E(H^c)$, i.e., iff $\{(A_j, B_j)\}_{j=1}^m$ is a biclique cover of $H^c$.
2. **Optimal Circulant Spectral Filter on $(C_7^c)^{\boxtimes r}$:** Define the symmetric circulant matrix $M_1$ on $\mathbb{Z}_7$ by its DFT eigenvalues $\mu(0) = 1$, $\mu(\pm 1) = -\alpha^*$, $\mu(\pm 2) = \mu(\pm 3) = +\alpha^*$. Using $\cos\frac{2\pi}{7} + \cos\frac{4\pi}{7} + \cos\frac{6\pi}{7} = -\frac{1}{2}$:
   $$7\,M_1(\pm 1) \;=\; 1 + 2\alpha^*\!\left(-\cos\frac{2\pi}{7} + \cos\frac{4\pi}{7} + \cos\frac{6\pi}{7}\right) \;=\; 1 - \alpha^*\!\left(1 + 4\cos\frac{2\pi}{7}\right) \;=\; \mathbf{0}.$$
   Hence $M_1$ is supported exclusively on $\{0, \pm 2, \pm 3\}$, and $M_1^{\otimes r}$ is supported exclusively on $\{0, \pm 2, \pm 3\}^r$ (closed neighborhoods of $(C_7^c)^{\boxtimes r}$), with top eigenvalue $1$ at $\omega = 0$ and $\max_{\omega \in \mathbb{Z}_7^r \setminus \{0\}} |\prod_{i=1}^r \mu(\omega_i)| = \alpha^*$.
3. **Bipartite Spectral Constraint on Every Coordinate:** For any coordinate $j \in [m]$ with $A_j = f_j^{-1}(0)$, $B_j = f_j^{-1}(2)$ and densities $q_A = |A_j|/7^r$, $q_B = |B_j|/7^r$, since $A_j \cap B_j = \emptyset$ and no edge of $(C_7^c)^{\boxtimes r}$ connects $A_j$ to $B_j$, we have $\frac{1}{7^r}\mathbf{1}_{A_j}^\top M_1^{\otimes r} \mathbf{1}_{B_j} = 0$. Expanding in Fourier space and applying Cauchy–Schwarz + Parseval gives:
   $$q_A q_B \;=\; -\sum_{\omega \neq 0} \left(\prod_{i=1}^r \mu(\omega_i)\right) \widehat{\mathbf{1}_{A_j}}(\omega)\,\overline{\widehat{\mathbf{1}_{B_j}}(\omega)} \;\le\; \alpha^*\sqrt{q_A(1-q_A)\,q_B(1-q_B)} \;\Longrightarrow\; \frac{q_A q_B}{(1-q_A)(1-q_B)} \;\le\; (\alpha^*)^2.$$
4. **Analytic Proof of Unique Maximum of $H(q_A, q_B, 1 - q_A - q_B)$:** On the feasible region $\mathcal{F} = \{q_A, q_B \ge 0,\; q_A + q_B \le 1,\; \frac{q_A q_B}{(1-q_A)(1-q_B)} \le (\alpha^*)^2\}$, the unconstrained maximum $(1/3, 1/3)$ violates $\frac{1}{4} > (\alpha^*)^2 \approx 0.0819$, so the concave maximum lies on $\partial\mathcal{F}$. On $q_A = 0$ or $q_B = 0$, $H \le 1 < 1.4363$; on $q_A + q_B = 1$, only the zero-entropy corners $(1,0),(0,1)$ lie in $\mathcal{F}$. Parameterize the active boundary $\frac{q_A q_B}{(1-q_A)(1-q_B)} = (\alpha^*)^2$ by $q_A(s) = \frac{\alpha^* s}{1 + \alpha^* s}$, $q_B(s) = \frac{\alpha^*}{s + \alpha^*}$ ($s = e^t \ge 1$ by symmetry), giving $q_C(s) = \frac{1 - (\alpha^*)^2}{(1 + \alpha^* s)(1 + \alpha^* s^{-1})} > 0$ for all $s \ge 1$. Differentiating $h(t) = (\ln 2) H(q_A, q_B, q_C)$ gives
   $$h'(t) \;=\; \frac{\alpha^* s}{(1 + \alpha^* s)^2 (s + \alpha^*)^2}\, F(s), \qquad F(s) \;:=\; (s + \alpha^*)^2 \ln\frac{1 - (\alpha^*)^2}{\alpha^*(s + \alpha^*)} \;-\; (1 + \alpha^* s)^2 \ln\frac{s(1 - (\alpha^*)^2)}{\alpha^*(1 + \alpha^* s)},$$
   with $F(1) = 0$ and $F'(s) = \big(2\ln\frac{1 - (\alpha^*)^2}{\alpha^*(s + \alpha^*)} - 1\big)(s + \alpha^*) - \big(2\ln\frac{s(1 - (\alpha^*)^2)}{\alpha^*(1 + \alpha^* s)} - 1\big)\alpha^*(1 + \alpha^* s) - \frac{(1 + \alpha^* s)^2}{s}$. Put $L_0 := \ln\frac{1-\alpha^*}{\alpha^*} = \ln(4\cos\frac{2\pi}{7}) \approx 0.913871$ and $L_{1.6} := \ln\frac{1-(\alpha^*)^2}{\alpha^*(1.6 + \alpha^*)} \approx 0.531001$. Since the first log decreases and the second increases in $s \ge 1$:
   - On $s \in [1, 1.6]$: bounding the first log by $L_0$ and the second by $L_0$ gives $s F'(s) \le C_1 s^2 - 2\alpha^* s - 1$ where $C_1 = (2L_0 - 1)(1 - (\alpha^*)^2) - (\alpha^*)^2 \approx 0.678023$; at $s = 1.6$, $C_1(1.6)^2 - 2\alpha^*(1.6) - 1 \approx -0.1801 < 0$ (and at $s = 1$, $-0.8944 < 0$), so by convexity of the quadratic, $F'(s) < 0$ on $[1, 1.6]$.
   - On $s \ge 1.6$: bounding the first log by $L_{1.6}$ and the second by $L_0$ gives $F'(s) \le p_s s + p_1 - 1/s$ where $p_s = (2L_{1.6} - 1) - 2L_0(\alpha^*)^2 \approx -0.0877 < 0$ and $p_1 = (2L_{1.6} - 2L_0 - 2)\alpha^* \approx -0.7916 < 0$, so $F'(s) < 0$ for **all** $s \ge 1.6$.

   Thus $F(s) < 0$ for all $s > 1$, so $H$ achieves its unique global maximum on $\mathcal{F}$ at $s = 1$, i.e., $q_A = q_B = q_{\max} = \frac{\alpha^*}{1+\alpha^*} = \frac{\sin(\pi/7)}{2\sin(3\pi/7)}$, with $H_{\max} = H(q_{\max}, q_{\max}, 1 - 2q_{\max}) \approx 1.4363092125$ bits.
5. **Entropy Subadditivity:** Since $(C_7^c)^{\boxtimes r}$ is twin-free, $F = (f_1, \dots, f_m)$ is injective on $\mathbb{Z}_7^r$. For $X \sim \mathrm{Unif}(\mathbb{Z}_7^r)$, $r\log_2 7 = H(X) = H(f_1(X), \dots, f_m(X)) \le \sum_{j=1}^m H(f_j(X)) \le m\,H_{\max}$, giving $m \ge \lceil (\log_2 7 / H_{\max})\, r \rceil = \lceil 1.9545616623\, r \rceil$. $\blacksquare$

---

## 4. Mutation 3 (Patch Target B): Exact Zero-Leakage Monodromy Rigidity & Quantitative Stability for All Abelian Covering Lifts of $C_7^c$ (`Theorem W9.3`)

In `diagnosis_wild.md` line 34, `@red-team` identified the exact geometric escape route around Theorem R-Emb: *"a near-Lovász $S_d$ only needs an approximate / diameter-$\ge 3$ graph $G_{U_k}$ whose slice Gram matrix is $e^{-o(d)}$-close to zero-leakage — e.g. missing edges or adding vertices to break diameter-2!"*

The canonical way to break $\mathrm{diam}(C_7^c) = 2$ while preserving exact 4-regularity, exact homomorphism $f: H \to C_7^c$, and local $(2, 2, 3)$ triangle structure is to pass to a **connected $q$-fold covering lift** $H \to C_7^c$ (which raises $\mathrm{diam}(H) \ge 3$, escaping $P_3^{\boxtimes m}$!). We now prove that **NO** connected Abelian $q$-lift of $C_7^c$ ($q \ge 2$) can achieve zero Hilbert-loop leakage — and prove an explicit quantitative lower bound on $\mathcal{D}_{\mathrm{loop}}^{(1)}(H)$!

### Theorem W9.3 (Exact Zero-Leakage Monodromy Rigidity & Quantitative Stability on Abelian $q$-Lifts — Proved)

*Let $\Gamma$ be **any** finite Abelian group of order $q \ge 2$, and let $H = \mathrm{Cay}\big(\mathbb{Z}_7 \times \Gamma,\; \{\pm(2, a), \pm(3, b)\}\big)$ be **any** connected Abelian $q$-lift of $C_7^c$ (so $f(t, \gamma) = t$ is a graph homomorphism $H \to C_7^c$). Define the spectral twist defect:*
$$\eta(H) \;:=\; \max_{\chi \in \widehat{\Gamma} \setminus \{1\}}\!\left(-\min_{\omega \in \mathbb{Z}_7}\left[1 + 2 g^*(2)\cos\!\left(\frac{4\pi\omega}{7} + \theta_2(\chi)\right) + 2 g^*(3)\cos\!\left(\frac{6\pi\omega}{7} + \theta_3(\chi)\right)\right]\right),$$
*where $\chi(a) = e^{i\theta_2(\chi)}$, $\chi(b) = e^{i\theta_3(\chi)}$, $g^*(2) = \frac{1}{2\cos(2\pi/7)}$, and $g^*(3) = \frac{1}{1+2\cos(\pi/7)}$. Then:*
1. *(Strict Positivity of $\eta(H)$):* **$\eta(H) > 0$ STRICTLY** for every connected Abelian $q$-lift ($q \ge 2$). In particular, an Abelian $q$-lift $H$ achieves $\mathcal{D}_{\mathrm{loop}}^{(1)}(H) = 0$ ($\vartheta(H) = 7q/\vartheta(C_7)$) **if and only if** $H \cong q \cdot C_7^c$ is disconnected with trivial monodromy!
2. *(Quantitative Hilbert-Loop Stability):* *With the explicit cyclotomic constant $C_0 := \frac{3}{2} + 2\cos\frac{2\pi}{7} \approx 2.7469796$,*
   $$\boxed{\mathcal{D}_{\mathrm{loop}}^{(1)}(H \to C_7^c) \;=\; 1 - \frac{7q}{\vartheta(H)\,\vartheta(C_7)} \;\ge\; \frac{\eta(H)}{2 C_0} \;>\; 0.}$$

*Proof (Exact 5-Line $\cot(\pi/7)$ Contradiction + Stability).*
1. **Strict Negativity of $\Psi(\theta_2, \theta_3) := \min_{\omega \in \mathbb{Z}_7} F(\omega; \theta_2, \theta_3)$:** Fix any nontrivial character $\chi \in \widehat{\Gamma} \setminus \{1\}$ with $(\theta_2, \theta_3) = (\theta_2(\chi), \theta_3(\chi))$. Because $H$ is connected, $\langle (2, a), (3, b) \rangle = \mathbb{Z}_7 \times \Gamma$, so NO character $(\omega_0, \chi)$ with $\chi \neq 1$ can evaluate to $1$ on both generators; thus $(\theta_2, \theta_3) \notin \{(4\pi k/7, 6\pi k/7) \bmod 2\pi : k \in \mathbb{Z}_7\}$. Shift $\omega \mapsto \omega + \omega_0$ by the unique $\omega_0 \in \mathbb{Z}_7$ placing $\tilde{\theta}_2 := \theta_2 + \frac{4\pi\omega_0}{7} \in [-\frac{\pi}{7}, \frac{\pi}{7}]$ (and let $\tilde{\theta}_3 := \theta_3 + \frac{6\pi\omega_0}{7} \bmod 2\pi$). Since $(\theta_2, \theta_3)$ is not one of the 7 trivial points, $(\tilde{\theta}_2, \tilde{\theta}_3) \neq (0, 0)$.  
   Suppose for contradiction that $F(\omega; \tilde{\theta}_2, \tilde{\theta}_3) \ge 0$ for $\omega \in \{\pm 1, \pm 2\}$. Using $F(\pm 1; 0, 0) = F(\pm 2; 0, 0) = 0$, the even and odd combinations are:
   $$S_1 := \frac{F(+1)+F(-1)}{2} = c_{1,2}(1 - \cos\tilde{\theta}_2) + c_{1,3}(1 - \cos\tilde{\theta}_3) \ge 0,$$
   $$S_2 := \frac{F(+2)+F(-2)}{2} = c_{2,2}(1 - \cos\tilde{\theta}_2) - |c_{2,3}|(1 - \cos\tilde{\theta}_3) \ge 0,$$
   $$|a_{11}\sin\tilde{\theta}_2 + a_{12}\sin\tilde{\theta}_3| = \frac{|F(+1)-F(-1)|}{2} \le S_1, \qquad |a_{21}\sin\tilde{\theta}_2 + a_{22}\sin\tilde{\theta}_3| = \frac{|F(+2)-F(-2)|}{2} \le S_2,$$
   where $c_{1,2} = 2g^*(2)|\cos\frac{4\pi}{7}|$, $c_{1,3} = 2g^*(3)|\cos\frac{6\pi}{7}|$, $c_{2,2} = 2g^*(2)|\cos\frac{6\pi}{7}|$, $|c_{2,3}| = 2g^*(3)\cos\frac{2\pi}{7}$, and $A = \begin{pmatrix} 2g^*(2)\sin\frac{4\pi}{7} & 2g^*(3)\sin\frac{6\pi}{7} \\ 2g^*(2)\sin\frac{\pi}{7} & 2g^*(3)\sin\frac{2\pi}{7} \end{pmatrix}$ is invertible ($\det A \approx 0.6571 > 0$). From $S_2 \ge 0$, we immediately get $1 - \cos\tilde{\theta}_3 \le \frac{c_{2,2}}{|c_{2,3}|}(1 - \cos\tilde{\theta}_2) \approx 3.246980\,(1 - \cos\tilde{\theta}_2)$. Inverting $A$ yields:
   $$|\sin\tilde{\theta}_2| \;\le\; |A^{-1}_{00}|\,S_1 + |A^{-1}_{01}|\,S_2 \;=\; b_2(1 - \cos\tilde{\theta}_2) + b_3(1 - \cos\tilde{\theta}_3) \;\le\; \left(b_2 + b_3\frac{c_{2,2}}{|c_{2,3}|}\right)(1 - \cos\tilde{\theta}_2) \;=\; \cot\!\left(\frac{\pi}{7}\right)(1 - \cos\tilde{\theta}_2),$$
   with $b_2 \approx 0.984172 > 0$, $b_3 \approx 0.336420 > 0$, and $b_2 + b_3\frac{c_{2,2}}{|c_{2,3}|} = \cot(\pi/7) \approx 2.076521$. If $\tilde{\theta}_2 \neq 0$, dividing by $1 - \cos\tilde{\theta}_2 > 0$ gives $\cot(|\tilde{\theta}_2|/2) \le \cot(\pi/7) \implies |\tilde{\theta}_2| \ge \frac{2\pi}{7}$, **contradicting $|\tilde{\theta}_2| \le \frac{\pi}{7}$**! Hence $\tilde{\theta}_2 = 0$, and $S_2 \ge 0$ forces $1 - \cos\tilde{\theta}_3 \le 0 \implies \tilde{\theta}_3 = 0$, contradiction. Therefore $\eta(H) > 0$.
2. **Quantitative Stability Bound:** Since $H$ is an Abelian Cayley graph, averaging any optimal Lovász dual over $\mathbb{Z}_7 \times \Gamma$ yields a group-invariant optimal dual $M_H$ with $M_H(0) = 1$, $M_H(\pm(2, a)) = y_2$, $M_H(\pm(3, b)) = y_3$, $\widehat{M_H}(\omega, \chi) \ge 0$ for all $(\omega, \chi)$, and $\widehat{M_H}(0, 1) = 1 + 2y_2 + 2y_3 = \frac{7q}{\vartheta(H)} = \vartheta(C_7)(1 - \delta)$ where $\delta := \mathcal{D}_{\mathrm{loop}}^{(1)}(H)$. Writing $e_1 := \widehat{M_H}(1, 1) \ge 0$, $e_2 := \widehat{M_H}(2, 1) \ge 0$, Lovász's identity $w_0 \widehat{M_H}(0,1) + 2w_1 e_1 + 2w_2 e_2 = M_H(0) = 1$ gives $2w_1 e_1 + 2w_2 e_2 = \delta$. Since $e_1 = 2\cos\frac{4\pi}{7}(y_2 - g^*(2)) + 2\cos\frac{6\pi}{7}(y_3 - g^*(3))$ and $e_2 = 2\cos\frac{6\pi}{7}(y_2 - g^*(2)) + 2\cos\frac{2\pi}{7}(y_3 - g^*(3))$, inverting this $2 \times 2$ linear system $B$ over the simplex $2w_1 e_1 + 2w_2 e_2 = \delta$ ($e_1, e_2 \ge 0$) gives:
   $$|y_2 - g^*(2)| + |y_3 - g^*(3)| \;\le\; C_0\,\delta, \qquad C_0 = \max_{j \in \{1, 2\}} \frac{|B^{-1}_{0, j-1}| + |B^{-1}_{1, j-1}|}{2 w_j} = \frac{3}{2} + 2\cos\frac{2\pi}{7} \approx 2.746980.$$
   Evaluating $\widehat{M_H}(\omega_*, \chi_*) \ge 0$ at the achieving pair $(\omega_*, \chi_*)$ for $\eta(H)$ gives $0 \le -\eta(H) + 2(|y_2 - g^*(2)| + |y_3 - g^*(3)|) \le -\eta(H) + 2C_0\,\delta$, hence $\delta \ge \frac{\eta(H)}{2C_0}$. $\blacksquare$

**Numerical Spot-Check (`verify_gen3_phase_d.py`):**
- Connected Cayley 2-lifts ($n = 14$): max ratio `0.936589 < 1` at `E = [4, 5, 9, 10]` (which has **all 7 $(0,2,4)$ triangles closed**, yet $\eta = 0.158834 \implies$ analytic LB $\delta \ge 0.028911$, capturing `45.6%` of true $\delta = 0.063411$ with zero SDP!).
- Connected Cayley 3-lifts ($n = 21$): max ratio `0.904250 < 1` at `E = [5, 10, 11, 16]`.
- Connected Cayley 4-lifts ($n = 28$): max ratio `0.910638 < 1` at `E = [5, 10, 18, 23]`.
- *(Note why even on `Z_14` with all triangles closed, $\mathcal{D}_{\mathrm{loop}} > 0$: global 7-cycle monodromy turns the $\pm 2$-cycle into bipartite $C_{14}$, driving the $k=1$ odd-sheet eigenvalue to $-0.158834 < 0$!)*

---

## 5. Honest Assessment & Gen 4 Roadmap (Deep Critical Sub-Window $\kappa \in (0.25, 0.3836]$)

1. **What Gen 3 Permanently Banked (Wild Track):**
   - **Thm W8.1 + Thm R-Emb + Thm W9.2:** Complete embedding rigidity for both dense $(C_7^{\boxtimes r})^c$ ($\Omega(5.25^r)$) and sparse $(C_7^c)^{\boxtimes r}$ ($\ge \lceil 1.95456\,r \rceil > 1.60619\,r$).
   - **Thm W9.1:** Exact, zero-leak, multiplicatively telescoping intermediate-step Hilbert-Loop Conservation Law unifying G6, S4, and W8.2 across every step $k \to k+r$ (replacing G6's $+5.496\%$ ceiling leak with `100%` exact capture on `S3`, `S4`, `S5_lin`).
   - **Thm W9.3:** First rigorous **non-diameter-2 stability / monodromy theorem** ruling out zero-leakage connected Abelian covering lifts of $C_7^c$ of arbitrary order $q \ge 2$.
2. **Exact Remaining Gap to Tier 1 (for Gen 4):**
   - `#39`'s $U_{8,2}$ ($\kappa = 0.25$) proves that $\mathcal{D}_{\mathrm{loop}}^{(k \to k+r)} = 0$ IS achievable up to $\kappa = 0.25$ ($k/r = 3$), so any Tier 1 proof via Theorem W9.1 MUST operate in the **deep critical sub-window $\kappa \in (0.25, 0.3836]$** (between $U_{8,2}$ at $\kappa = 0.25$ and the bottom of the critical window $\kappa^* = 0.3837$).
   - **Gen 4 Wild Attack Target:** Combine Theorem W9.1's exact kernel condition ($\operatorname{range}(\widehat{X}(\omega)) \subseteq \ker(M_k)$ for all $\omega \in \mathcal{A}_r \setminus \{0\}$) with a **non-covering / higher-degree generalization of Theorem W9.3** (e.g., bounding $\mathcal{D}_{\mathrm{loop}}^{(k \to k+r)}$ when $G_{U_k} \subset C_7^{\boxtimes k}$ has high average degree $d_2 \ge 2$ like `S5_lin`'s $\mathrm{Hex}_7$ where `g(2)/g(3) = 2.000 != 2.247`, OR proving a spectral-entropy / Fourier-support lower bound directly on the active-mode projection of $X_{k+r}$ in $\kappa \in (0.25, 0.3836]$!).
