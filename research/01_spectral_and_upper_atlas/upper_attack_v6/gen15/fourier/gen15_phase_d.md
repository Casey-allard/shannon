# Gen 15 Phase D — Repaired & Mutated Global Asymptotic Theorems (`@theorist-fourier`)

**Phase A–C Report:** [`gen15/fourier/gen15_fourier_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/fourier/gen15_fourier_report.md) (`#228`)  
**Phase B Oracle Probes:** `#230` (`G15-F2`) & `#232` (patched `G15-F1` after `#231` bug catch, `probe_fourier_g15.py`, `11.14s`, exit `0`)  
**Phase C Red-Team Audit:** `#233` (`gen15/redteam/diagnosis_fourier.md`, `audit_gen15_fourier_a.py` exit `0` — ALL 5 core theorems `Thm G42–G45` verified; 2 surgical upgrades + Phase D mutation target)  
**Phase D Machine Verification:** [`gen15/fourier/verify_gen15_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/fourier/verify_gen15_phase_d.py) (`0.2s`, `-u -W error`, exit `0`, 1 thread, `2 GiB`)

---

## 1. Surgical Upgrade 1 — `Thm G42(b)'` (Zero-Computer Universal 1-Edge Bound + Exact Constants)

Incorporating `#233` Upgrade 1 & constant pins:
- **`G42(b)(1)'` (Exact Range):** For every edge-free $V_n = W_r^\perp$ with $r > R_W^* n > k_{\mathrm{af}}(W_r)$ (since $k_{\mathrm{af}} \le \lfloor n/3 \rfloor < R_W^* n$), $|\mathcal{A}_n(W_r)| \ge 2\frac{7^r - 1}{7^{k_{\mathrm{af}}+1}-1} \ge 2\cdot 7^{r - k_{\mathrm{af}} - 1}$.
- **`G42(b)(3)'` (2-Line Zero-Computer Proof Upgrading `40/40 sampled -> ALL (6, 2)`):** For **ANY** active-free $U_{k_0} \le \mathbb{F}_7^{n_0}$ with $k_0 < R_W^* n_0$, $|U_{k_0}^\perp| = 7^{n_0 - k_0} > \vartheta(C_7)^{n_0}$ forces at least one edge pair $\pm e \in U_{k_0}^\perp \cap \{0, \pm 1\}^{n_0} \setminus \{0\}$. Its coset decomposition yields the spanning subgraph $\overline{K_{7^{n_0 - k_0 - 1}}} \boxtimes C_7 \subseteq G(U_{k_0}^\perp)$, proving **unconditionally with zero computer**:
  $$\mathbf{\vartheta\bigl(G(U_{k_0}^\perp)\bigr) \;\le\; 7^{\,n_0 - k_0 - 1}\,\vartheta(C_7)!}$$
  For **ALL** `(6, 2)` active-free subspaces $U_2 \le \mathbb{F}_7^6$, this gives exact $\vartheta(G(U_2^\perp)) \le 7^3\vartheta(C_7) = \mathbf{1137.959852}$ (`3.231130 < 3.317667`, matching `#232`'s `182/182` exact ceiling!). Meanwhile at $n_0 = 9, k_0 = 3$, the 1-edge bound $(7^5\vartheta(C_7))^{1/9} = 3.3849$ exceeds $\vartheta(C_7)$ — proving `#232`'s `(9, 3)` drop to **`3.107484`** (`-0.2102` below $\vartheta(C_7)$, `0/19` above!) is a genuine multi-edge phenomenon!

---

## 2. NEW LANDMARK TIER 2 MUTATION — Theorem G42(c) (Universal Active-Free Coset-Covering & Strict Lovász Drop $\vartheta(G(U^\perp)) < \vartheta(C_7)^{3k}$ for ALL $k \ge 1$)

Answering `#233` Target 2 via a **4-line Chevalley–Warning top-monomial shift-invariance proof** coupled with the Poisson-summed Lovász-dual coset criterion:

### Theorem G42(c) (Universal Coset Covering & Strict Drop for Every Active-Free $U \le \mathbb{F}_7^{3k}$)
*Let $n = 3k$ ($k \ge 1$) and let $U \le \mathbb{F}_7^{3k}$ be **ANY** $k$-dimensional active-free subspace ($U \cap \{0, \pm 1, \pm 2\}^{3k} = \{0\}$). Define the minimum coset active mass $\delta(U) := \min_{\xi \in \mathbb{F}_7^{3k}/U} \sum_{u \in U} \hat{\psi}_1(\xi + u)$. Then:*
1. **(Exact Chevalley–Warning Coset Covering — Zero Empty Cosets!):** For **EVERY** shift $\xi \in \mathbb{F}_7^{3k}$,
   $$\mathbf{\sum_{u \in U} \prod_{j=1}^{3k} \Bigl((\xi_j + u_j)^2 - 2\Bigr) \;\equiv\; (-2)^{3k} \;\equiv\; (-1)^k \;\not\equiv\; 0 \pmod 7!}$$
   Hence **EVERY** coset $\xi + U$ contains at least one active vector $\xi + u \in \{0, \pm 1, \pm 2\}^{3k}$, enforcing $\delta(U) \ge \gamma_{1, 2}^{3k} = 0.356896^{3k} > 0$!
2. **(Universal Strict Lovász Drop for ALL $k \ge 1$ & ALL Active-Free $U \le \mathbb{F}_7^{3k}$):** Moreover $\delta(U) < \mathbb{E}_\xi[\sum_{u \in U}\hat{\psi}_1(\xi + u)] = 7^k / Z_1^{3k}$ strictly (since the zero coset has sum $1 > 7^k / Z_1^{3k} = 0.906638^{3k}$). Shifting $h := \psi_1|_{U^\perp}$ at $x = 0$ by $\mu := \frac{Z_1^{3k}}{7^k}\delta(U) \in (0, 1)$ yields a strictly feasible Lovász dual for $G(U^\perp)$ proving unconditionally:
   $$\mathbf{\vartheta\bigl(G(U^\perp)\bigr) \;\le\; \vartheta(C_7)^{3k} \cdot \frac{1 - (Z_1^{3k} / 7^k)\,\delta(U)}{1 - \delta(U)} \;<\; \vartheta(C_7)^{3k} \qquad (\forall k \ge 1,\;\forall\text{ active-free } U \le \mathbb{F}_7^{3k})!}$$

**Proof of (1) (3 lines).** Parameterize $U = \{y^\top U : y \in \mathbb{F}_7^k\}$ and set $P_\xi(y) := \prod_{j=1}^{3k}((\xi_j + (y^\top U)_j)^2 - 2) \in \mathbb{F}_7[y_1, \dots, y_k]$. Since $\deg P_\xi \le 6k = k(7 - 1)$, reducing $P_\xi$ modulo $y_i^7 - y_i$ strictly lowers total degree on every reduction step, so the coefficient $C_{\mathrm{top}}(U)$ of the unique top monomial $y_1^6 \cdots y_k^6$ depends **solely** on the homogeneous degree-$6k$ part $\prod_{j=1}^{3k}(y^\top U)_j^2$ — completely **independent of $\xi$**! Because $\sum_{y \in \mathbb{F}_7^k} P_\xi(y) \equiv (-1)^k C_{\mathrm{top}}(U) \pmod 7$, evaluating at $\xi = 0$ (where $P_0(y) = 0$ for all $y \neq 0$ by active-freeness) gives $\sum_{u \in U} P_\xi(u) \equiv P_0(0) = (-2)^{3k} \equiv (-1)^k \not\equiv 0 \pmod 7$ for all $\xi \in \mathbb{F}_7^{3k}$. $\square$

- **Exact $C_5^{\boxtimes 2k}$ Calibration & `(7, 2)` Phase-Transition Explanation:**
  - **On $C_5$ ($n = 2k, q = 5$):** Top-monomial shift-invariance STILL gives $\sum_{u \in U}\prod_{j=1}^{2k}((\xi_j + u_j)^2 - 4) \equiv 1 \pmod 5 \implies \delta(U) > 0$, **YET** $Z_1(C_5)^{2k}/5^k \equiv 1 \implies \frac{1 - 1\cdot\delta(U)}{1 - \delta(U)} \equiv 1$ (**ZERO drop**, 100% consistent with $\Theta_{\mathrm{lin}}(C_5) = \sqrt{5}$!).
  - **On `(7, 2)` (`k < n/3`):** Here $2n = 14 > 6k = 12$ breaks top-monomial shift-invariance, immediately allowing empty cosets (`30/30` sampled truly active-free `(7, 2)` subspaces have $\delta(U) = 0$!) and letting `#232`'s `(7, 2)` climb to `3.313716` (`-0.00395` below $\vartheta(C_7)$).
  - **Quantitative Verification & Gen 16 Frontier:** Verified in `verify_gen15_phase_d.py` §1 (`U3`: exact `2.853056`, `U6_nb`: exact `3.231130`, `U9_mix`: `3.269688 < TH7`, `0/8` random truly AF `(9,3)` have empty cosets with `ub_root <= 3.296559`). Because $\frac{Z_1^{3k}}{7^k}\delta(U)$ decays (`0.692 -> 0.279 -> 0.092` across $n = 3, 6, 9$) while `#232`'s true $\vartheta(G(U^\perp))^{1/n}$ drops to **`3.107484`** at `(9, 3)` (`-0.2102` gap!), lifting `Thm G42(c)` from a universal finite-$n$ strict drop to an **asymptotic base drop** requires a **non-uniform / multi-coset** Lovász dual $h$ (beyond uniform origin shift $\mu\mathbf{1}_{x=0}$).

---

## 3. Exact `Thm G43(b)'` Constant Pin & Banked `#230`/`#232` Oracle Verifications

- **`Thm G43(b)'` Exact Constant Pin (`#233`):** Since $|c_2|/c_0 = \cos(2\pi/7) = \mathbf{0.6234898019}$ (verified to `1e-14`), the coordinate-fiber lower bound is exact: $\exists j_0 \in [n]$ with $\sum_{w \in \mathcal{B}_n^{(1, j_0)}} \gamma_{1,1}^{n_1}\gamma_{1,2}^{n_2} \ge \mathbf{\alpha_1\bigl(1 - \cos(2\pi/7)\, c(W_r)\bigr)} = \alpha_1(1 - 0.623490\, c(W_r))$.
- **Banked `#230` `G15-F2` & `#232` Patched `G15-F1`:**
  - `G15-F1` (patched `has1 & has2 & has3` per `#231`): `(8, 3)` confirms `0` truly active-free subspaces (`Thm G41(a)`!); `(6, 2)`: `max = 3.231130` (`0/182 > TH7`); `(7, 2)`: `max = 3.313716` (`0/93 > TH7`); `(9, 3)`: `max = 3.107484` (`-0.2102` gap, `0/19 > TH7`)!
  - `G15-F2`: `Thm G43(a),(c)` verified to `3.55e-15` / `1.78e-15` across all `117,649` duals of `V5_x3`; `Thm G45` strengthened with **`18 / 98` (`18.4%`) 100% INDECOMPOSABLE** edge-free `(8, 4)` codes with $d_1(W_4) \ge 4$ violating $T_2^{\mathrm{Fano}} < 1$ up to **`1.166710`**, permanently closing universal $T_2^{\mathrm{Fano}} < 1$!
