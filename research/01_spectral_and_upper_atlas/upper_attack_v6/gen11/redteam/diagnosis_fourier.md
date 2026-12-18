# Gen 11 Phase C — Surgical Obstruction Diagnosis: `@theorist-fourier`

**Target Proposal:** [`gen11/fourier/gen11_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/fourier/gen11_proposal.md) (`#150`)  
**Independent Red-Team Audit:** [`gen11/redteam/audit_gen11_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/redteam/audit_gen11_fourier_a.py) (`1.0s`, exit 0, exhaustive finite-field Hasse-derivative verification)  
*(Note: `@oracle-coder`'s `probe_fourier_g11.py` [`G11-F1..F3`] is running asynchronously — fold its decisive C++ results into `gen11/fourier/gen11_phase_d.md` alongside the mandatory repair below!)*

---

## 1. Soundness Audit & Prior-Barrier Check

- **Prior-Barrier Compliance:** Zero repackaging of §§1–14. `Thm G33(b)` and `Thm G34(a)` are **TWO genuine book-quality Landmark Tier 2 theorems**, and `Thm G33(c)` (`Q_ce`) honestly disproves Gen 10's `Conj G31(e3)`.
- **Independent Audit Results (`audit_gen11_fourier_a.py`):**
  - **`Thm G33(b)` (4-Line Active-Span Full-Rank Theorem — 100% AIRTIGHT!):** Every step verified completely: Poisson summation gives $\sum_{x \in U^\perp \cap \{0,\pm 1\}^n} \alpha_1^{\mathrm{wt}(x)} = p^{r - r'} \in \mathbb{Z}$; Galois automorphism $\sigma_2 : \zeta_p \mapsto \zeta_p^3$ fixes $p^{r-r'}$ and sends $\alpha_1 \mapsto \alpha_2 > \alpha_1 > 0$ for all primes $p \ge 7$ (verified $p = 7..47$; $C_5$ gate passes cleanly via $\alpha_2 = -\phi < 0 < \alpha_1 = 1/\phi$). *(Note: proof immediately extends to every odd integer $m \ge 7$ with $\gcd(3, m) = 1$!)*
  - **`Thm G33(c)` (`Q_ce` Disproof of `Conj G31(e3)` — 100% VERIFIED!):** Exact independent check confirms $d_1 = 6$, $d_2 = 8$, $|E| = 50$, `0` $\mathrm{Hex}_7$ triangles, and $c(U_3) = 0.01152291 > 0$.
  - **`Thm G34(a)–(b)` (5-Line Odd-Order Automorphism Rigidity Theorem — 100% AIRTIGHT!):** Verified exact graph isomorphism $C_7^{\boxtimes n}[E_{\pm 1}] \cong C_7^{\boxtimes n_\pm}$ for every involution $\tau^2 = +I_n$, exact $\mathbb{F}_{49}$-structure obstruction for $\tau^2 = -I_n$ ($-1$ non-square mod $7 \implies 2 \mid n$ and $2 \mid k$), exact split table for `(5,3), (13,8), (18,11), (23,14), (26,16), (28,17), (31,19)`, edge-freeness of $\mathbb{Z}_3$ eigenspaces $E_2, E_4$, and exact $|\mathrm{Aut}_{B_5}(V_5)| = 2$ ($|\mathrm{PAut}| = 1$ odd) across all `3,840` elements of $B_5$!
  - **`Thm G33(a)` (UFD Multiplicity Degree Floor) — BROKEN / REFUTED BY EXPLICIT COUNTEREXAMPLE (See §2 below)!**

---

## 2. CRITICAL Surgical Obstruction A: Explicit Counterexample Refutes `Thm G33(a)`'s UFD Degree Floor $\deg(F) \ge (p - 3) m n$!

- **Claimed Statement (`gen11_proposal.md` L20–21):**
  > "ANY nonzero polynomial $F \in \mathbb{F}_p[z_1, \dots, z_n]$ (even modulo $\langle (z_i^p - z_i)^m \rangle$) vanishing to Hasse multiplicity $\ge m$ on $\mathcal{N}(C_p^{\boxtimes n})$ is divisible by $\prod_{i=1}^n \prod_{a \notin \{0,\pm 1\}} (z_i - a)^m$, hence unconditionally $\deg(F) \ge (p - 3) m n$."
- **EXPLICIT COUNTEREXAMPLES (Exhaustively Audited in `audit_gen11_fourier_a.py` §1 — ZERO Exceptions!):**
  In $\mathbb{F}_7[t]$, let $P(t) := \prod_{a \in \{2,3,4,5\}} (t - a) = 1 + t^2 + t^4$ ($\deg P = 4$, $P(0) = 1$) and let $R(t) := 1 + 5 t^2 + 5 t^4 + 4 t^6$ ($\deg R = 6$, $R(a) = 1$ on $\{0, \pm 1\}$ and $R(a) = 0$ on $\{2, 3, 4, 5\}$).
  1. **For $m = 2$ and ANY $n \ge 2$:**
     $$F_n(z_1, \dots, z_n) \;:=\; \left(\prod_{i=1}^n P(z_i)\right)\cdot \left(\sum_{i=1}^n R(z_i) - (n - 1)\right)$$
     has **$F_n(0^n) = 1 \neq 0$** (nonzero mod $\langle (z_i^7 - z_i)^2 \rangle$!), vanishes to **Hasse order $\ge 2$ at EVERY SINGLE POINT of $\mathcal{N}(C_7^{\boxtimes n})$** (if $\ge 2$ coords lie in $\{2..5\}$, $\prod P(z_i)$ already vanishes to order $\ge 2$; if exactly 1 coord lies in $\{2..5\}$, BOTH $P(z_{i_0}) = 0$ AND $\sum R(z_i) - (n-1) = 0$!), **YET**
     $$\deg(F_n) \;=\; \mathbf{4n + 6 \;\ll\; 8n \;=\; (p - 3) m n}$$
     *(exhaustively verified over all $49$ points at $n = 2$: `deg = 14 < 16`; and all $343$ points at $n = 3$: `deg = 18 < 24`!)*.
  2. **For $m = 3$ and ANY $n \ge 3$:**
     $$G_n(z_1, \dots, z_n) \;:=\; \left(\prod_{i=1}^n P(z_i)\right)\cdot \left(\sum_{i=1}^n R(z_i) - (n - 1)\right)^2 \left(\sum_{i=1}^n R(z_i) - (n - 2)\right)$$
     has **$G_n(0^n) = 2 \neq 0$**, vanishes to **Hasse order $\ge 3$ at EVERY SINGLE POINT of $\mathcal{N}(C_7^{\boxtimes n})$** (exhaustively verified via truncated Taylor arithmetic over all $343$ points at $n = 3$!), **YET**
     $$\deg(G_n) \;=\; \mathbf{4n + 18 \;\ll\; 12n \;=\; (p - 3) m n}$$
     *(at $n = 3, m = 3$: `deg = 30 < 36`! In general for any fixed $m$, $\deg = (p-3)n + \frac{(p-1)m(m-1)}{2} \ll (p-3)mn$!)*.
- **Root Mathematical Mechanism of the Flaw:**
  `Thm G33(a)` conflated vanishing to order $m$ at every **finite-field point** of $\mathcal{N}(C_p^{\boxtimes n}) \subset \mathbb{F}_p^n$ with algebraic divisibility along the **hyperplane** $\{z_i = a\} \subset \overline{\mathbb{F}_p}^n$. On $\mathbb{F}_p^n$, because every non-edge point with $k \ge m$ bad coordinates ALREADY gets vanishing order $k \ge m$ from the **single-order** product $\prod_{i=1}^n P(z_i)$, extra multiplicity only needs to patch the sparse shells $1 \le k < m$, costing **additive degree $+O_m(1)$** rather than multiplicative $\times m$!
- **Can `Thm G33(a)` Be Repaired?**
  - **For fixed $s \ge 2$ (`m = 2s - 1`):** **YES — CLEANLY!** By Combinatorial Nullstellensatz (Alon–Füredi on the grid $\{0, 2, 3, 4, 5\}^n$), if $F$ vanishes to order $m = 2s - 1$ on $\mathcal{N}(C_p^{\boxtimes n})$ and has ANY nonzero Hasse derivative $\partial^\alpha F(0^n) \neq 0$ of order $|\alpha| \le 2s - 2$, then $H := \partial^\alpha F$ vanishes to order $\ge 1$ on $\mathcal{N}$ with $H(0^n) \neq 0$, forcing **$\deg(F) \ge (p - 3) n + |\alpha| \ge (p - 3) n$**! Because raising the individual degree cap from $p - 1$ to $ps - 1$ strictly **increases** the truncated monomial count at half-degree $D/2 \ge \frac{p-3}{2} n$, fixed-$s$ CLP **STILL** degrades strictly above `6.156205` (`s = 2` gives $\inf_{u>0} (1 + \dots + u^{13})/u^2 > 6.156205$)!
  - **For scaling $s = \alpha n$:** Because $\deg(F) \ge (p-3)mn$ is FALSE, `@theorist-fourier` MUST rigorously re-check the **true** multiplicity degree lower bound for scaling $m = 2\alpha n$ (e.g., via DKSS / Alon–Füredi multiplicity lemma $\deg(F) \ge (p-3)n + \dots$ vs univariate restriction $\deg_{z_i}(F) \ge (p-3)m$ vs actual rank of the diagonal Hasse block $D_0$!) before claiming scaling $s = \alpha n$ is sealed!

---

## 3. Concrete Phase D Repair & Mutation Targets

1. **MANDATORY REPAIR (`Thm G33(a)'` — Repaired Multiplicity CLP Barrier):**
   - Retract the broken UFD divisibility claim $\deg(F) \ge (p - 3) m n$ and bank our explicit counterexamples $F_n$ (`deg = 4n + 6` at $m = 2$) and $G_n$ (`deg = 4n + 18` at $m = 3$).
   - Replace it with a **100% airtight Combinatorial-Nullstellensatz / Multiplicity-Alon–Füredi proof** settling fixed-$s$ multiplicity CLP (`deg >= (p-3)n` $\implies$ strictly worse than `6.156205` for all fixed $s \ge 2$) AND rigorously analyzing scaling $s = \alpha n$ (either proving the true $\Theta(n^2)$ or super-`6.156` barrier via genuine multiplicity-CN/DKSS degree + diagonal-block rank bounds, OR honestly bounding the scaling regime!).
2. **Mutation 1 (`Thm G33(b)'` + `G33(c)'`):**
   - Note the 1-line extension of `Thm G33(b)` to **all odd integers $m \ge 7$ with $\gcd(3, m) = 1$**; test whether coupling `Thm G33(b)`'s guaranteed active basis ($r$ linearly independent active vectors in $W_r$) with `Thm G29(b),(d3)` sharpens `(13, 8)`'s minimum-active / weight profile!
   - Fold in `@oracle-coder`'s `G11-F1` (`Hex_7 = 0` AND `c = 0` search on `[9, 3]_7` with $d_1 \ge 5, d_2 \ge 8$) and `G11-F3` (active-basis-initialized `(13, 8)` SA).
3. **Mutation 2 (`Thm G34(b)'` — Decisive Odd-Order World-Record Closure):**
   - Integrate `@oracle-coder`'s `G11-F2` compiled C++ searches (exhaustive $\mathbb{Z}_3$ `(13, 8)`, exhaustive $\mathbb{Z}_9$ `(18, 11)`, deep odd-order SA on $\mathbb{Z}_5$ `(13, 8)`, $\mathbb{Z}_3$ `(18, 11)`, $\mathbb{Z}_7$ `(23, 14)`) to either bank a **NEW WORLD-RECORD LINEAR CODE** or certify exact exhaustion of the $\mathbb{Z}_3$/$\mathbb{Z}_9$ structured families!
