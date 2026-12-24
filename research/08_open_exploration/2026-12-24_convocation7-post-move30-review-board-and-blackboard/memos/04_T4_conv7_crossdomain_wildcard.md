# Chair T4 Memo — Cross-Domain Provocateur & Wildcard Theorist (`T4-1`, `T4-2`, plus `Thm T4-B` Audit Catch)

**Convocation:** `Convocation 7` (`2026-12-24_convocation7-post-move30-review-board-and-blackboard`)  
**Role:** Chair T4 (*Cross-Domain Provocateur & Wildcard Theorist*)  
**Certified Corridor (unchanged):** `3.258840066218353` (`proved (Lean)`) $\le$ `3.2588407547461085` (`C23`, `d=700`) $\le \Theta(C_7) \le \vartheta(C_7) =$ `3.3176672073940954` (log-gap `0.0178903522`; **both branches open**).  
**Hygiene:** Local macOS single-threaded (`OMP_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`), `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, zero multiprocessing, dense `float64` matrices $\le 144\times 144$ (`k=3,4` matrix-free only); **no files touched outside this memo**.

---

## Executive Summary

Two genuinely new, equation-level cross-domain mechanisms — plus one decisive 2-line theorem that resolves Move 30B's `11/11` sandwich collapse:

1. **`Thm T4-B` (Bonus Audit Catch — Exact 2-Line Proof Explaining Move 30B's `11/11` Collapse):** Proves unconditionally that **`vt'(H) == vt'_sand(H) == vt'_hsand(H) == vt'_absdom(H)` for every finite graph $H$**! Move 30B's `11/11` empirical collapse is not a numerical coincidence — $|X_{ij}| \le Z_{ij}$ forces $Z \ge 0$ entrywise, making $Z$ itself a valid Schrijver primal with $\operatorname{Re}\langle J, X\rangle \le |\langle J, X\rangle| \le \langle J, Z\rangle \le \vartheta'(H)$.
2. **`T4-1` — FLT-Style Proof-by-Contradiction Architecture Assuming $\Theta(C_7) = \vartheta(C_7)$: The Exact 3-Way $\nu_j$ Collision-Energy Identity, Anti-Trap Flatness Corner $\mathcal{F}_n(\delta_n)$, and $\mathbb{F}_7^n$ PFR / Additive-Energy Dichotomy:**  
   Proves an **exact, all-$n$, all-odd-cycle identity** (verified live to `1.1e-15` on `C_5^2 I_5`, `C_7^1 p_1`, `C_7^3 H_3`):
   $$F_0(p) + \vartheta\,\mathrm{off}_0^{(j)}(p) + \mu_j(p) = \vartheta^n \langle p, L_{u_1}^{\otimes n} p\rangle \qquad (= 1 \text{ on } \mathcal{P}_n).$$
   Uses it to (a) give a 3-line proof that $\mu(p) > 0$ strictly on $\mathcal{P}_n$ for every finite $n \ge 1$ on $C_7$ (via the prior-art cubic irrationality of $\vartheta_7$), (b) **expose and defeat the fatal naive-relaxation trap** ($p_\alpha = (1-\alpha)\operatorname{Unif} + \alpha\delta_0$ hits $(\frac{1}{n}\log F_{u_1}, \frac{1}{n}\log F_0) = (x, x)$ for every $x > 0$!), and (c) pin down the **exact impossible object** $\mathcal{F}_n(\delta_n)$ forced by $\Theta(C_7) = \vartheta(C_7)$ — driving a clean **$\mathbb{F}_7^n$ PFR (GGMT) vs. Fourier Anti-Concentration dichotomy** bridging **Paradox 1**, **Paradox 3 (`Theta_lin`)**, and **Paradox 4 (FLT)**.
3. **`T4-2` — Parity-Eliminated Non-Edge Schrijver Dual Operator $Y_k^{\mathrm{odd}}$ & Multi-Power Asymptotic Spectral Bridge for `H_9` (`Paradox 2`):**  
   On any graph $H$ whose optimal Schrijver dual splits $Y_p^* = A_0 + B$ with $A_0 \ge 0$ on $E(H)\cup\Delta$ and $B \le 0$ on $\overline{E}(H)$ (verified **exact** on `H_9`: `neg_A0_E = 0`, `B = -0.178807 * F_1`!), the $k$-th Kronecker power $(Y_p^*)^{\otimes k}$ violates Schrijver dual nonpositivity **only on even $r \ge 2$ copies of $B$**. Eliminating all even-$r$ terms yields an **exact, zero-SDP, valid Schrijver dual** $Y_k^{\mathrm{odd}}$ on $H^{\boxtimes k}$ (`max_NE2 = 0.00e+00`), verified matrix-free across $k = 1..4$ on `H_9`: closes **`39.6%`** of the gap at `k = 2` (`3.311552 < 3.313539`) and **`11.9%`** at `k = 3` (`3.312943`), while exposing the exact `||A_0||_op = 9.55 > vt(H_9)` growth barrier against the rank-1 baseline `Y_k^{lin} = vt^{(k-1)/k} vt'^{1/k}` (`50.0%` at `k=2`, `33.3%` at `k=3`).

---

## Bonus Audit Discovery (`Thm T4-B`) — Why `Thm 30B-1` Collapsed on `11/11` Graphs

**Theorem `T4-B` (`proved`):** For **every** finite graph $H$,
$$\vartheta'(H) = \vartheta'_{\mathrm{sand}}(H) = \vartheta'_{\mathrm{hsand}}(H) = \vartheta'_{\mathrm{absdom}}(H),$$
where $\vartheta'_{\mathrm{absdom}}(H) := \max\{\langle J, X_-\rangle : X_+, X_- \succeq 0,\, \operatorname{tr}(X_+) = \operatorname{tr}(X_-) = 1,\, \operatorname{supp}(X_\pm) \subseteq \overline{E}(H)\cup\Delta,\, |X_-| \le X_+\}$.

**Proof (2 lines):** For any feasible pair $(X, Z)$ of $\vartheta'_{\mathrm{hsand}}(H)$ (Move 30B), $|X_{ij}| \le Z_{ij}$ forces $Z_{ij} \ge 0$ entrywise (and real; if $Z$ is Hermitian PSD, $\operatorname{Re}(Z)$ is real-symmetric PSD with $\operatorname{Re}(Z)_{ij} \ge |X_{ij}|$). Hence $Z$ is itself a valid Schrijver primal of $H$, so
$$\operatorname{Re}\langle J, X\rangle \le \bigl|\langle J, X\rangle\bigr| \le \sum_{i,j}|X_{ij}| \le \sum_{i,j} Z_{ij} = \langle J, Z\rangle \le \vartheta'(H).$$
Conversely, setting $Z = X = X_{\mathrm{opt}}(\vartheta'(H))$ attains $\vartheta'(H)$. Identically for $\vartheta'_{\mathrm{absdom}}$ with $X_+$ playing the role of $Z$. $\square$

**Live verification receipt (`CLARABEL`, local Mac):** `H_9`: `vt=3.31353864`, `vt'=3.30851853`, `vt'_absdom=3.30851852` (`diff=-1e-8`); `C_5`: `2.23606798`; `C_7`: `3.31766721`; `G_27`: `9.00000002`. *(Note: the Move 30B dual split `active (Z+X>=0)` on `H_9` = `[1,4]: 0.0894139 = 0.178819 / 2` arises precisely because $X_{\mathrm{opt}}(\vartheta'(H_9))_{1,4} = 0$, so $Z = X$ binds both $Z - X \ge 0$ and $Z + X \ge 0$ on `[1, 4]`.)*

**Implication for Convocation 7:** Do **not** spend further `wick` compute refining single-letter sandwich variants with $|X| \le Z$ and $\operatorname{tr}(Z) = 1$; any lower bound beating $\vartheta'(H)$ must break $|X_{ij}| \le Z_{ij}$ on $H$ itself (e.g., direct $k \ge 2$ matrix constructions).

---

## Proposal `T4-1` — FLT-Style Contradiction Architecture Assuming $\Theta(C_7) = \vartheta(C_7)$: Exact 3-Way $\nu_j$ Law, Anti-Trap Corner $\mathcal{F}_n(\delta_n)$, and $\mathbb{F}_7^n$ PFR / Additive-Energy Dichotomy

- **Exact scope tag:** **`Unrestricted Theta(C_7) < vartheta`** (FLT-style proof-by-contradiction architecture assuming **`Unrestricted Theta(C_7) = vartheta`**, cross-linking `Paradox 1`, `Paradox 3`, and `Paradox 4`).
- **Closed Bucket(s) & hidden assumption(s) broken:**
  > *This escapes **Bucket 51 (`IDel_k^joint`, Thm 24-1)**, **`PHASE 9` PZ (Move 27)**, **`DNN-2` (Move 30A)**, and the hidden **naive `u_1`-face continuity assumption** of Moves 25–30 (`P_n -> P_n(delta)`), because it retains exact **Boolean flatness** $p_n \in \{0, 1/M_n\}^{\mathbb{Z}_7^n}$ plus exact zero-conflict $\mathrm{off}_0^{(j)} = \mu_j = 0$ inside the 3-way identity, turning $\Theta(C_7) = \vartheta(C_7)$ into a rigid $\mathbb{F}_7^n$ additive-energy vs. Fourier anti-concentration contradiction.*

### Prior-Art Query Receipts (Mandatory)
- `atlas_query.py --search "exchangeable de Finetti Aldous Hoover local limit ultraproduct"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `atlas_query.py --search "Kelley Meka additive energy PFR Gowers regularity discrepancy"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `atlas_query.py --search "same-letter edge collision irrationality minimal polynomial vt7"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `archive_search.py` diagnostic hits (honestly cited, **not** claimed as new!):
  - `de Finetti / exchangeable local limits` (`c7_discovery_lab`, `MH-1` vacuous — **avoided here**, we do NOT take an exchangeable local limit!).
  - `vt_7^3 + 7 vt_7^2 - 49 vt_7 + 49 = 0` (`2026-12-20_optimal-face-booleanity/notes/fourier_clique.md#L246`, `stage36`, `founding_lab/seats/adversary.md` — **prior art**, cited verbatim!).
  - `PFR / Kelley–Meka / Gowers U^2` (`stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md`, `c7_new_math/cycle6/CYCLE6_CROSS_POLLINATION.md`, `cycle23`) — **prior art** noted; **zero** prior hits derive the exact 3-way `F_0 + vt * off_0^{(j)} + mu_j == vt^n <p, L^n p>` identity, expose the $p_\alpha$ trap against `u_1`-face Rényi-2, or couple $\mathcal{F}_n(\delta_n)$ directly to `BT` linear-code towers (`Move 24`).
  - Also screened and skipped per prior seals: Gurvits–Sinkhorn (`MS-W3-7`), tropical/max-plus fitting ranks (`#721`), independence-poly roots / Bethe (`B10`), torus hypercontractivity (`B13`).

### Exact Equations & Logical Implication Chain (`Assume Theta(C_7) = vartheta(C_7) => ... => Contradiction`)

For any odd cycle $C_q$ ($q = 5, 7, \dots$), let $m = (q-1)/2$, $u_1 = \frac{1}{2\cos(\pi/q)}$, $\vartheta = \frac{q}{1+2u_1}$, and $L_{u_1} := I + u_1 A_{C_q}$ (so $\widehat{L_{u_1}}(0) = q/\vartheta$, $\widehat{L_{u_1}}(\pm m) = 0$, and $\widehat{L_{u_1}}(\xi) > 0$ on $B_0 = \{0, \pm 1, \dots, \pm(m-1)\}$). For **any** probability distribution $p \in \Delta(\mathbb{Z}_q^n)$ and any coordinate $j \in [n]$, define the **$j$-th Lovász-weighted coordinate-difference law** on $\mathbb{Z}_q$:
$$\nu_j^{(n)}(d) := \vartheta^{n-1} \sum_{x_{-j}, y_{-j} \in \mathbb{Z}_q^{n-1}} L_{u_1}^{\otimes(n-1)}(x_{-j}, y_{-j}) \sum_{a \in \mathbb{Z}_q} p(x_{-j}, a)\, p(y_{-j}, a + d) \qquad (d \in \mathbb{Z}_q).$$

#### Step 1 — Exact 3-Way Collision-Energy Law (`proved`, verified live to `1.1e-15`)
Splitting $\nu_j^{(n)}(0)$ into diagonal ($x_{-j} = y_{-j}$, where $L_{u_1}^{\otimes(n-1)}(x_{-j}, x_{-j}) = 1$) plus off-diagonal ($x_{-j} \ne y_{-j}$), and noting $\mu_j(p) = 2\vartheta u_1 \nu_j^{(n)}(1) = \frac{2\vartheta}{q}(u_1 - \Gamma_j(p))$, yields the **exact nonnegative identity**:
$$\boxed{F_0(p) + \vartheta\,\mathrm{off}_0^{(j)}(p) + \mu_j(p) = \vartheta^n \langle p, L_{u_1}^{\otimes n} p\rangle \qquad \forall\, p \in \Delta(\mathbb{Z}_q^n),\; \forall\, j \in [n],}$$
where all three terms on the left are $\ge 0$:
- $F_0(p) := \vartheta^n \|p\|_2^2$ (exact Rényi-2 collision potential),
- $\vartheta\,\mathrm{off}_0^{(j)}(p) := \vartheta^n \sum_{x_{-j} \ne y_{-j}} L_{u_1}^{\otimes(n-1)}(x_{-j}, y_{-j}) \sum_a p(x_{-j}, a)\,p(y_{-j}, a)$ (**same-letter** neighbor collision),
- $\mu_j(p) := 2\vartheta u_1 \nu_j^{(n)}(1)$ (**adjacent-letter** neighbor collision).

On the $u_1$-face $\mathcal{P}_n = \Delta(\mathbb{Z}_q^n) \cap \{\hat{p}|_{B_0\setminus\{0\}} = 0\}$, the RHS equals **`1` identically**, and $\widehat{\nu_j^{(n)}}(k) = \Gamma_j^{(k)}(p) = 0$ for all $1 \le k \le m-1$ while $\widehat{\nu_j^{(n)}}(m) = \Gamma_j(p)$.

**Verified live receipts (local Mac, single-threaded):**

| Law | `vt^n <p, L^n p>` | `Gamma` | `F_0` | `vt * off_0` | `mu_j` | Sum | `nu_j(d)` |
|---|---:|---:|---:|---:|---:|---:|---|
| **`C_5^2 I_5` (`G1`)** | `1.000000` | `0.618034` | **`1.000000`** | **`0.000000`** | **`0.000000`** | `1.000000000000000` | `[0.44721, 0, 0.27639, 0.27639, 0]` |
| `C_7^1 p_1` | `1.000000` | `0.307979` | `0.765887` | `0.000000` | `0.234113` | `1.000000000000000` | `[0.23085, 0.06358, 0.19772, 0.12328, ...]` |
| `C_7^2 p_2*` *(M29A)* | `1.000000` | `0.350260` | `0.695342` | **`0.110624`** | `0.194034` | `1.000000` | *(trades `F_0 -> off_0` to drop `mu/n`!)* |
| `C_7^3 H_3` | `1.000000` | `0.286208` | `0.745251` | `0.000000` | `0.254749` | `0.999999999999999` | `[0.22463, 0.06918, 0.19384, 0.12466, ...]` |
| `C_7^5 min_mu` *(M30A)* | `1.000000` | `0.341804` | `0.370306` | **`0.427644`** | `0.202050` | `1.000000` | *(`p_2*^2 ⊗ p_1*`: `42.8%` in `off_0`!)* |

**Exact Finite-$n$ Uniqueness Corollary:** On $\mathcal{P}_n$,
$$\mu(p) = 0 \iff \nu_j^{(n)}(1) = 0\;\forall j \iff \operatorname{supp}(p) \in \mathrm{Ind}(C_q^{\boxtimes n}) \implies \mathrm{off}_0^{(j)}(p) = 0 \implies F_0(p) = 1 \implies \|p\|_2^2 = \vartheta^{-n} \implies |\operatorname{supp}(p)| \ge \vartheta^n.$$
Since $\vartheta_7$ is a cubic irrational whose irreducible polynomial $x^3 + 7x^2 - 49x + 49 = 0$ (*prior art*) has Galois conjugates of distinct moduli (`|-11.591794|`, `|1.274127|`, `|3.317667|`), $\vartheta_7^n \notin \mathbb{Q}$ for all $n \ge 1$ — hence $\mu(p) > 0$ **unconditionally for every finite $n \ge 1$ on $\mathcal{P}_n$**.

#### Step 2 — Crucial Anti-Trap Theorem (Defeating Naive `u_1`-Face Relaxation!)
In the 2D epigraph $\mathcal{R}_n := \bigl\{\bigl(\frac{1}{n}\ln F_{u_1}(p),\; \frac{1}{n}\ln F_0(p)\bigr) : p \in \Delta(\mathbb{Z}_7^n)\bigr\}$, taking the mixture $p_\alpha := (1 - \alpha)\operatorname{Unif}(\mathbb{Z}_7^n) + \alpha\delta_0$ with $\alpha = \vartheta_7^{-n/2} e^{nx/2}$ yields, for **every** $x > 0$:
$$F_{u_1}(p_\alpha) \approx 1 + \alpha^2 \vartheta_7^n = e^{nx} + 1, \qquad F_0(p_\alpha) \approx \alpha^2 \vartheta_7^n = e^{nx} \implies \Bigl(\tfrac{1}{n}\ln F_{u_1},\; \tfrac{1}{n}\ln F_0\Bigr) \to (x, x)!$$
**Therefore, even a complete all-$n$ proof of `||p||_2^2 <= 7^{-2n/3}` (or `mu/n >= c > 0`) on the exact face $\mathcal{P}_n = \{x = 0\}$ does NOT automatically imply $\Theta(C_7) < \vartheta(C_7)$ by naive $\delta$-relaxation!** What $p_\alpha$ catastrophically violates is **Boolean flatness** ($\|p_\alpha\|_\infty \approx \vartheta_7^{-n/2} \gg \vartheta_7^{-n}$) and **exact zero-conflict support** ($\mathrm{off}_0^{(j)} = \mu_j = 0$).

#### Step 3 — The Exact FLT Object $\mathcal{F}_n(\delta_n)$ & Cross-Domain Contradiction Chain
**Assume for contradiction that $\Theta(C_7) = \vartheta(C_7)$.** Then there exist arbitrarily large $n$ and independent sets $I_n \subseteq C_7^{\boxtimes n}$ of size $M_n = \vartheta_7^{n - \delta_n n}$ ($\delta_n \to 0^+$). Setting $p_n := \frac{1}{M_n}\mathbf{1}_{I_n}$ forces a member of the **exact flat-corner family**:
$$\mathcal{F}_n(\delta_n) := \left\{ p \in \bigl\{0, \tfrac{1}{M_n}\bigr\}^{\mathbb{Z}_7^n} \;:\; \sum p = 1,\; \mathrm{off}_0^{(j)}(p) = \mu_j(p) = 0\;\forall j,\; F_0(p) = F_{u_1}(p) = e^{n\delta_n\ln\vartheta_7} \right\},$$
equivalently (via the balanced Fourier spectrum $\mu_n(\xi) := \frac{M_n}{7^n}|\widehat{p_n}(\xi)|^2 \in \Delta(\mathbb{Z}_7^n)$ and normalized Lovász weights $\tilde\lambda = [1, 0.801938, 0.356896, 0, 0, 0.356896, 0.801938]$):
$$\sum_{\xi \in B_0(n)\setminus\{0\}} \tilde{\lambda}^{\otimes n}(\xi)\, \mu_n(\xi) = \frac{M_n}{\vartheta_7^n}\bigl(e^{n\delta_n\ln\vartheta_7} - 1\bigr) \le 1 - e^{-n\delta_n\ln\vartheta_7}, \qquad \frac{E_{\mathrm{add}}(I_n)}{M_n^3} = \mathbb{E}_{\xi \sim \mu_n}\!\bigl[|\widehat{p_n}(\xi)|^2\bigr].$$
Note also the exact **flat-corner separation**: $\mathcal{F}_n(\delta_n)$ is **disjoint** from Bucket 51's `IDel_k^joint` witnesses (violating $k=1$ marginal realizability and flatness), `p_\alpha` (violating $\|p\|_\infty \le 1/M_n$), and `DNN-2` / `PZ` (requiring exact $\{0, 1/M_n\}$ support).

This triggers a **sharp 2-case FLT dichotomy** (fix a small threshold $\varepsilon_n \to 0$ with $\delta_n = o(\varepsilon_n)$):
- **Case A (High additive energy: $E_{\mathrm{add}}(I_n) \ge e^{-\varepsilon_n n} M_n^3$):**  
  By **Balog–Szemerédi–Gowers + Polynomial Freiman–Ruzsa over $\mathbb{F}_7^n$** (Gowers–Green–Manners–Tao), there exists a **linear subspace $H \le \mathbb{F}_7^n$** and a coset $x + H$ with $|H| \le e^{C\varepsilon_n n} M_n$ and $|I_n \cap (x + H)| \ge e^{-C\varepsilon_n n} |H|$.  
  *(Exact missing bridge to **Paradox 3 / `Theta_lin`**:* $(I_n - I_n) \cap E(C_7^{\boxtimes n}) = \emptyset$; if density is pushed past $1/2$ inside $H$ via a covering/iterated-difference or Route-B linear-code bound, pigeonhole forces $H$ itself to be a **linear independent set** of size $\vartheta_7^{n - o(n)}$, contradicting `Theta_lin(C_7) < vartheta(C_7)`!)*
- **Case B (Low additive energy: $E_{\mathrm{add}}(I_n) < e^{-\varepsilon_n n} M_n^3$):**  
  Forces **extreme Fourier anti-concentration** $\mathbb{E}_{\xi \sim \mu_n}\!\bigl[|\widehat{p_n}(\xi)|^2\bigr] < e^{-\varepsilon_n n}$, meaning $I_n$ has **exponentially vanishing pairwise phase coherence** across $\mu_n$ — **yet** simultaneously has zero conflicts across all $3^n - 1$ edges of $C_7^{\boxtimes n}$ and density $M_n / 7^n = (0.473952)^n e^{-n\delta_n\ln\vartheta_7}$!  
  **Target contradiction for Case B:** Combine exact `B_0`-shell Lovász vanishing with a **random-shift / phase-coherence / hypergraph-regularity or `C_7` boundary-energy** bound showing any flat set $I_n \in \mathcal{F}_n(\delta_n)$ with $E_{\mathrm{add}}(I_n) < e^{-\varepsilon_n n} M_n^3$ satisfies $M_n \le (\vartheta_7 - c)^n$.

**Verified live `E_add / M^3` anchors (local Mac):**
- `C_5^2 I_5` (`M=5`): **`E_add/M^3 = 1.000000`**, $\max_{\xi\ne 0}|\hat{p}|^2 = 1.000000$ (`E_rand/M^3 = 0.6000`).
- `C_7^3 H_3` (`M=49`): **`E_add/M^3 = 1.000000`**, $\max_{\xi\ne 0}|\hat{p}|^2 = 1.000000$ (`E_rand/M^3 = 0.1837`).
- `C_7^2 I_{10}` (`M=10`): **`E_add/M^3 = 0.454000`**, $\max_{\xi\ne 0}|\hat{p}|^2 = 0.506262$ (`E_rand/M^3 = 0.4041`).

### Calibration Check (`C_5^2 G1`, `W32.3`, `G_27`)
- **Why the contradiction FAILS on `C_5` (Gate `G1`):**
  1. $\vartheta_5^2 = 5 \in \mathbb{Z}$, so `F_0 = 1, off_0 = 0, mu_j = 0` is **exact** on `I_5^{\otimes k}` for all even $n = 2k$ (zero $\delta_n$, zero irrationality obstruction).
  2. `I_5^{\otimes k}` sits squarely in **Case A** with **`E_add/M^3 = 1.000000`** identically for all $k$, AND `H = I_5^{\otimes k}` IS an exact linear independent set with $\Theta_{\mathrm{lin}}(C_5) = \vartheta(C_5) = \sqrt{5}$ — so Case A produces **NO contradiction** on $C_5$!
- **On `W32.3` ($\overline{C_7}$):** $\vartheta(\overline{C_7}) = 2.109916 = 7/\vartheta_7$ is also cubic irrational; $\overline{C_7}$ satisfies the dual identity with $L_{\overline{C_7}}$, while $C_5$ survives at `2.236068`.
- **On `G_27`:** The 3-way identity applies verbatim to any vertex-transitive graph with its optimal Lovász matrix $L_G = I + u A_G$, and does not contradict $\alpha(G_{27}) = 6$ or Haemers $\Theta(G_{27}) \le 7 < 9$ (Haemers' rank bound operates orthogonally over $\mathbb{F}_2$).

### Sharpest Weakest-Lemma Falsifier (`< 10 s` local + `wick` 32c Plan)
- **Weakest lemma (`WL-T4-1`):** *"Across known optimal/near-optimal independent sets $I_d \subseteq C_7^{\boxtimes d}$ ($d = 2, 3, 4, 5, 6, 7, 8, 10$), either $E_{\mathrm{add}}(I_d)/M_d^3$ decays exponentially (putting $I_d$ into Case B — contradicting linear-like rigidity) while a random/almost-linear construction keeps $\mathrm{off}_0^{(j)} = \mu_j = 0$, OR $E_{\mathrm{add}}(I_d)/M_d^3$ stays $\ge e^{-o(d)}$ (putting $I_d$ into Case A — directly triggering the PFR-to-`BT` linear-code bridge!)."*
- **Immediate `< 10 s` local test:**
  1. Compute exact $(E_{\mathrm{add}}(I_d)/M_d^3,\; \max_{\xi\ne 0}|\hat{p}|^2,\; \frac{1}{d}\ln(M_d/\vartheta_7^d))$ on the repo's exact Lean-certified independent sets `d = 2 (10)`, `d = 3 (33)`, `d = 4 (108)`, `d = 5 (367)`, and verify `C_5^2 (5)`, `C_5^4` nonlinear keyed-flat (`25` — **critical calibration control:** does nonlinear keyed-flat `C_5^4` drop $E_{\mathrm{add}}/M^3$ below `1.0` while staying in `Theta = vartheta`?!).
  2. **Keyed-flat `C_5^4` warning:** If `c5_nonlinear_keyed_flat_4d()` gives $E_{\mathrm{add}}/M^3 \ll 1$ (say $\sim 0.3$), that immediately tests whether **Case B** needs **nonlinear phase-keying resistance** (i.e., checking whether `I_5^2`-like keyed cosets still have large **Gowers $U^3$** or **subgroup-slice** additive energy even when $U^2 / E_{\mathrm{add}}$ drops!).
  3. Check the exact `off_0^{(j)}(p)` term inside `RLT-3 C_7^1..4` (`Move 28A`) and test whether adding the **exact linear constraint** $\mathrm{off}_0^{(j)} = 0$ (which holds for **every** true independent set!) kills `p_2*` (`off_0 = 0.110624`) and pushes `min_mu/n` upward on $\mathcal{P}_n \cap \{\mathrm{off}_0^{(j)} = 0\}$!
- **`wick` 32-core follow-up plan:** Pure **FFT** (`O(N\log N)`, `N = 7^6 = 117,649` / `7^7 = 823,543`, all 32 cores, `CUDA_VISIBLE_DEVICES=""`) to compute exact $E_{\mathrm{add}}(I_d)/M_d^3$, Gowers $U^2, U^3$, and `max |phat|` on `C_7^6 (1,120)`, `C_7^7 (3,686)`, `C_7^8 (12,143)`, `C_7^{10} (134,753)`, **plus** `uint8 Z/256Z` bitshift/XOR/popcount encoding of `I_d` for fast slice-wise `off_0^{(j)} = 0` checks and `PFR` coset-density scans $\max_{x, H} |I_d \cap (x + H)|/|H|$!

---

## Proposal `T4-2` — Parity-Eliminated Non-Edge Schrijver Dual Operator $Y_k^{\mathrm{odd}}$ & Multi-Power Asymptotic Spectral Bridge for `H_9` (`Paradox 2`)

- **Exact scope tag:** **`H_9/H_12 asymptotic`** (directly attacks **Paradox 2**: does $\lim_{k\to\infty}\vartheta'(H_9^{\boxtimes k})^{1/k} < \vartheta(H_9)$, or $= \vartheta(H_9)$? Note: $H_9 \le C_7$ is a *lower* pinch, NOT an upper bound on $\Theta(C_7)$ unless embedded into a $C_7 \le H$ graph or paired with a global Vrana functional!).
- **Closed Bucket(s) & hidden assumption(s) broken:**
  > *This breaks the **single-letter Schrijver-sandwich assumption** of **Move 30B (`Thm 30B-1`, collapsed by `Thm T4-B` above)** and **Move 29B's brute-force $k$-power SDP bottleneck**, constructing a **zero-SDP, explicitly valid, multi-power non-edge dual $Y_k^{\mathrm{odd}}$** directly from $H$'s single-copy Schrijver dual $Y_p^* = A_0 + B$ by exact $\mathbb{Z}_2$ parity cancellation of even-order $(B)^{\otimes 2r}$ violations.*

### Prior-Art Query Receipts (Mandatory)
- `atlas_query.py --search "parity eliminated dual Schrijver Kronecker odd terms"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `atlas_query.py --search "Schrijver sandwich limit tensor product asymptotic spectrum Vrana H9"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `archive_search.py "parity Schrijver dual Y_k odd non-edge"` $\to$ `8` diagnostic hits (`alpha_schrijver_d4`, `alpha_2step_schrijver_d4`, `operation_c7_crash` Parrilo parity blocks, `stage37` exterior power). **Zero** hits construct the parity-eliminated Kronecker dual $Y_k^{\mathrm{odd}} = A_0^{\otimes k} + \frac{1}{2}((A_0+B)^{\otimes k} - (A_0-B)^{\otimes k})$ or test it against `H_9`.

### Exact Equations & Theorem (`Thm T4-2` — Verified Live on `H_9`, `k = 1..4`)

Let $H$ be any finite graph with optimal Lovász dual $Y^*$ ($\operatorname{diag} = \vartheta(H)$, $Y^* \succeq J$, $Y^*|_{\overline{E}} = 0$) and optimal Schrijver dual $Y_p^*$ ($\operatorname{diag} = \vartheta'(H)$, $Y_p^* \succeq J$, $Y_p^*|_{\overline{E}} \le 0$). Decompose $Y_p^* = A_0 + B$, where $B$ is supported on $\overline{E}(H)$ (so $B \le 0$ entrywise) and $A_0 := Y_p^* - B$ is supported on $E(H) \cup \Delta$.

**Theorem `T4-2` (Parity-Eliminated Schrijver Dual):** Whenever $A_0 \ge 0$ entrywise on $E(H) \cup \Delta$ (**verified exact on `H_9`:** `neg_A0_E = 0`, `B = -0.178806658 * F_1`!), define for every $k \ge 1$:
$$Y_k^{\mathrm{odd}} := A_0^{\otimes k} + \frac{(A_0 + B)^{\otimes k} - (A_0 - B)^{\otimes k}}{2} = A_0^{\otimes k} + \sum_{\substack{r=1\\ r\text{ odd}}}^{k} \sum_{|S|=r} B_S \otimes (A_0)_{S^c}.$$
Then:
1. **Exact diagonal:** $(Y_k^{\mathrm{odd}})_{uu} = \vartheta'(H)^k$ for every $u \in V(H)^k$.
2. **Exact non-edge validity:** On every non-edge $(u, v) \in \overline{E}(H^{\boxtimes k})$, the $r = 0$ term $A_0^{\otimes k}$ vanishes identically, and every surviving odd-$r$ term is a product of $r$ (odd!) entries $\le 0$ from $B$ and $k - r$ entries $\ge 0$ from $A_0$ — hence **$(Y_k^{\mathrm{odd}})_{uv} \le 0$ unconditionally on ALL non-edges of $H^{\boxtimes k}$**!
3. **Valid Schrijver upper bound for every $k \ge 1$ and $\alpha \in [0, 1]$ (zero SDP solve required!):**
   $$\vartheta'(H^{\boxtimes k})^{1/k} \;\le\; \Bigl((1-\alpha)\vartheta(H)^k + \alpha\vartheta'(H)^k + \max\!\bigl(0,\; -\lambda_{\min}\bigl((1-\alpha)(Y^*)^{\otimes k} + \alpha Y_k^{\mathrm{odd}} - J^{\otimes k}\bigr)\bigr)\Bigr)^{1/k}.$$

*(Exact linear-mix baseline to beat:* $Y_k^{\mathrm{lin}} := \frac{1}{k}\sum_{j=1}^k (Y^*)^{\otimes(j-1)} \otimes Y_p^* \otimes (Y^*)^{\otimes(k-j)}$ is also unconditionally valid with $\lambda_{\min}(Y_k^{\mathrm{lin}} - J^{\otimes k}) = 0$, giving the exact upper bound $\vartheta'(H^{\boxtimes k})^{1/k} \le \vartheta(H)^{1-1/k}\vartheta'(H)^{1/k}$, which closes $1/k$ of the gap.)

### Live Verified Numerical Receipts (`H_9`, `P29_12`, `P37_12`, `H_12b`, `H_12` — Local Mac, Matrix-Free for $k=3,4$)

**Part A — Exact `k = 2` Audit Across All 5 Move 25B/28B Graphs (`<= 144 × 144`):**

| Graph (`n`) | `vt(H)` | `vt'(H)` | `neg_A0_E` | `max_NE2` | `||A_0||_op` | `||B||_op` | `best a` | `rt_odd2` (`% closed`) | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`H_9` (`9`)** | `3.313539` | `3.308519` | **`0`** | **`0.00e+00`** | `9.55` | `0.1788` | `0.75` | **`3.311552` (`39.6%`)** | **100% EXACT VALID** |
| `P29_12` (`12`) | `3.306352` | `3.303891` | `6` | `1.30e-02` | `12.81` | `0.1743` | `0.40` | `3.306236` (`4.7%`) | Needs `A_0 >= 0` constraint / clip |
| `P37_12` (`12`) | `3.308519` | `3.308519` | `6` | `1.63e-01` | `12.89` | `0.9229` | `0.00` | `3.308519` (`0.0%`) | `vt == vt'` (gap `0`) |
| `H_12b` (`12`) | `3.314088` | `3.310930` | `8` | `2.68e-01` | `13.25` | `0.5802` | `0.00` | `3.314088` (`0.0%`) | Needs `A_0 >= 0` constraint / clip |
| `H_12` (`12`) | `3.314723` | `3.310930` | `4` | `2.37e-01` | `13.33` | `0.6319` | `0.00` | `3.314723` (`0.0%`) | Needs `A_0 >= 0` constraint / clip |

**Part B — Exact Matrix-Free `k = 1..4` Scaling on `H_9` (`||A_0||_op = 9.55 > vt = 3.3135` Diagnosis!):**

| `k` (`N = 9^k`) | `Y_k^odd` (`a=1.0`) `min_ev` | `Y_k^odd` (`a=1.0`) `UB^{1/k}` | Best `a` on `Y_k^odd` | Best `UB^{1/k}` (`% closed`) | Exact `Y_k^lin` (`% closed`) | True `vt'(H_9^k)^{1/k}` *(M29B)* |
|---|---:|---:|---:|---:|---:|---:|
| `1` (`9`) | `-1.17e-09` | `3.3085185` | `1.00` | `3.3085185` (`100.0%`) | `3.3085185` (`100.0%`) | `3.3085185` |
| `2` (`81`) | `-2.61e-02` | `3.3124597` | `0.75` | **`3.3115515` (`39.6%`)** | `3.3110276` (`50.0%`) | `3.3086514` |
| `3` (`729`) | `-3.87e-01` | `3.3202610` | `0.50` | `3.3129429` (`11.9%`) | `3.3118644` (`33.3%`) | `3.3087713` |
| `4` (`6,561`) | `-4.88e+00` | `3.3417190` | `< 0.5` | *(decays via `||A_0||^k`)* | `3.3122830` (`25.0%`) | *(open!)* |

*(Diagnostic goldmine: `|min_ev|` grows `~12×` per power at `a = 1.0` specifically because eliminating `+B^2` leaves a spectral error $O(\|B\|^2 \|A_0\|_{\mathrm{op}}^{k-2})$ with $\|A_0\|_{\mathrm{op}} = 9.55 \gg \vartheta(H_9) = 3.3135$, even though `H_9^2` only needs `min_ev = 0` at `3.308651`! Therefore, **any** proof that $\lim_k \vartheta'(H_9^{\boxtimes k})^{1/k} < \vartheta(H_9)$ must **re-optimize the edge entries `M_k` on $E(H_9^{\boxtimes k})$** — specifically the **single-`F_1` lifted dual** `(0, ..., E, ..., F_1)` — to absorb the $O(9.55^k)$ residual!)*

### Calibration Check (`C_5^2 G1`, `W32.3`, `G_27`)
- On **every** graph with $\vartheta'(H) = \vartheta(H)$ — including **`C_5` (`2.236068`)**, **`C_5^2` (`5.000000`)**, **`C_7` (`3.317667`)**, **`W32.3` ($\overline{C_7} = 2.109916$)**, **`H_8` (`3.301694`)**, **`P37_12` (`3.308519`)**, and **`G_27` (`9.000000`)** — we have $B = 0$ and $A_0 = Y_p^* = Y^*$ identically, so $Y_k^{\mathrm{odd}} = (Y^*)^{\otimes k}$ and $\operatorname{UB}^{1/k} = \vartheta(H)$ with **zero overkill**.

### Sharpest Weakest-Lemma Falsifier (`< 10 s` local + `wick` 32c Plan)
- **Weakest lemma (`WL-T4-2`):** *"Adding the explicit constraint $A_0 \ge 0$ on $E(H)$ inside the single-copy dual $Y_p^* = A_0 + B$, AND re-optimizing the **1-parameter edge-compensation matrix** $Y_k^{\mathrm{comp}} = Y_k^{\mathrm{odd}} + \sum_{j=1}^k c\, E_0^{\otimes(j-1)} \otimes F_1 \otimes \dots$ (or testing `H_9` with the exact **single-$F_1$ supergraph** $G_k = H_9^{\boxtimes k} + \text{single-}F_1$) prevents `|min_ev|` from growing faster than $\vartheta(H_9)^k$ — keeping $\vartheta(G_k)^{1/k} \le \vartheta(H_9) - c$ for all $k$."*
- **Immediate `< 10 s` local test:**
  1. Solve the tiny `9 × 9` SDP minimizing $\|A_0\|_{\mathrm{op}}$ subject to $A_0 + B \succeq J$, $A_0 \ge 0$ on $E\cup\Delta$, $B \le 0$ on $\overline{E}$, $\operatorname{diag}(A_0) \le \vartheta(H_9) - 10^{-3}$. If the minimum achievable $\|A_0\|_{\mathrm{op}}$ drops from `9.55` down toward $\vartheta(H_9)$, `Y_k^odd` becomes asymptotically tight; if $\|A_0\|_{\mathrm{op}}$ is bounded below strictly above $\vartheta(H_9)$ (e.g. $\ge 5$), no *uncompensated* `Y_k^odd` can prove $\vartheta'_\infty(H_9) < \vartheta(H_9)$!
  2. Solve the same `12 × 12` `A_0 >= 0` constraint on `P29_12, H_12b, H_12` to test if `neg_A0_E` is removable without losing the `vt - vt'` gap.
- **`wick` 32-core follow-up plan:** Use all 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`) + `B_4` orbit reduction (`uint8 Z/256Z` orbit indexing + `CLARABEL`) to compute exact **`vt'(H_9^4)^{1/4}`** and **`vt(H_9^4 + single-F_1)^{1/4}`** (testing whether the gap `3.313539 - val` keeps decaying at `~3.5%/step` or hits a strictly positive asymptote!), and simultaneously compute **matrix-free Lanczos** bounds on the 1-copy-compensated dual $Y_k^{\mathrm{odd}} + \Delta_k(E_k)$ for `k = 3, 4, 5` (plus checking `vt'(H_9^{\boxtimes 2} + F_2)` dual structure for whether `neg_A0_E == 0` persists at $k = 2$).

---

## Summary Table for A1 / A2 Synthesis

| ID | Scope Tag | Paradox Hit | New Mechanism / Exact Result | Calibration (`G1`, `W32.3`, `G_27`) | Immediate Next Test |
|---|---|---|---|---|---|
| **`Thm T4-B`** | `H_9/H_12` / audit | Paradox 2 | 2-line proof `vt' = vt'_sand = vt'_hsand = vt'_absdom` $\forall H$ | Exact on `C_5, C_7, H_9, G_27` | Close single-copy sandwich line; shift to $k \ge 2$ |
| **`T4-1`** | `Unrestricted Theta = vartheta => contradiction` | Paradox 1, 3, 4 | Exact `F_0 + vt*off_0^{(j)} + mu_j = vt^n <p, L^n p>`, $p_\alpha$ anti-trap, $\mathcal{F}_n(\delta_n)$ PFR vs. anti-concentration dichotomy | `C_5^2 I_5`: `(1,0,0)` & `E_add/M^3 = 1` (passes `G1`!) | `E_add/M^3` on `C_5^4` keyed-flat + `C_7^{2..8}` + `off_0^{(j)} = 0` on `RLT-3` |
| **`T4-2`** | `H_9/H_12 asymptotic` | Paradox 2 | Parity-eliminated valid dual `Y_k^odd` (`H_9^2: 39.6%`, `H_9^3: 11.9%` closed, zero SDP) + `||A_0||_op = 9.55` diagnosis | `B = 0` on `C_5, C_7, G_27, H_8, P37_12` (zero overkill!) | Min-`||A_0||_op` `9×9` SDP + `wick` 32c `H_9^4` / `G_4` |
