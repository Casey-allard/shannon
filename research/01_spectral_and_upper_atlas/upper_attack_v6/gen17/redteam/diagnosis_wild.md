# Red-Team Phase C Surgical Obstruction Diagnosis — Track Wild (Gen 17)

**Audited Report:** [`gen17/wild/gen17_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/wild/gen17_proposal.md) (`#263`)  
**Independent Verification Script:** [`gen17/redteam/audit_gen17_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/redteam/audit_gen17_wild_a.py) (`4s`, single-threaded, `prlimit --as=2147483648`, `-u -W error`, **exit `0`**, zero warnings).

---

## 1. Verdict Summary

| Claim | Status | Key Independent Verification |
|---|---|---|
| **Thm W25.1(a)–(b)** (4-line Lovász spectral-gap & Hausdorff–Young exponential vertex-isoperimetry) | **PASS (100% VERIFIED)** | All 4 proof steps airtight (including abelian Cayley $M_1 \mathbf{1} = N \mathbf{1}$ via complementary slackness $\widehat{B}(0) = \vartheta(G)$ and Riesz–Thorin $L^r(\nu_{\mathrm{count}}) \to L^{2q}(\mu_{\mathrm{unif}})$). All 4 graphs (`C_7, C_5, C_7^c, C_7 x C_7^c`) match exact `Psi_HY(1)` (`2.368904, 2.495424, 3.724017, 8.818493`) and `Psi_HY(th^0.5)` to `<1e-5`. |
| **Thm W25.2(a)** (Small-fiber combinatorial shadows $\Phi_{\mathrm{comb}}^{(k)}(0..3) = 0, 3^k, 5\cdot 3^{k-1}, 7\cdot 3^{k-1}$) | **PASS WITH POLISH** | Exhaustively verified on BOTH $C_7^{\boxtimes 2}$ (`9, 15, 21`) AND $C_7^{\boxtimes 3}$ (`27, 45, 63`). Report omitted the general-$k$ proof for $m = 3$ — **complete 6-line 3-case inclusion–exclusion proof supplied below** for Phase D! |
| **Thm W25.2(b)–(c)** (Uncovered saturation, forced exponential overlap, Hoffman/KW container barrier) | **PASS WITH MINOR TYPO FIX** | `S_5(367)` `t*=3, k=2` (`0.1922 vs 0.1899`, `98.82%` tight) & Hoffman `0.210929 * 7^n` exact. **Typo caught (L62):** $\log_7 \vartheta(C_7) = \mathbf{0.616299}$ (not `0.61614`), so the exact overlap base is $(3\vartheta/7)^{\log_7\vartheta} = \mathbf{1.242238^n}$ (not `1.242129^n`). |
| **Thm W25.3(a)** (Schatten-$p$ fitting functional $\psi_p$, $p\ge 1$ & PSD barriers, Haemers27 strict separation) | **PASS ON MAIN CLAIMS + SURGICAL GAP ON L85 (`lim_{p->0+} psi_p = minrk_C`)** | Soundness (Cauchy/Thompson interlacing), $\boxtimes$-submultiplicativity, $p\ge 1$ barrier ($\ge N$), 3-line PSD barrier ($\ge \vartheta\vartheta^c{}^p$), and Haemers27 strict separation `p in (0, 0.13576729)` all 100% airtight. **Surgical catch on L85:** `lim_{p->0+} psi_p(G) = minrk_C(G)` is **unproved** (see Łojasiewicz $L > 1$ subtlety below), AND creates a sharp **Minrank-Collapse Tension**: if $\psi_p(G) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ (or $H_f(G)$) holds, `B8` traps $\psi_p(C_7^{\boxtimes k})^{1/k} \ge 3.5$ permanently! |
| **Thm W25.3(b)** (Exterior $\bigwedge^r V$, disjoint-$\ell_p$, skew-Pfaffian $T_m$-fitting closures) | **PASS (VERIFIED)** | $\det(T_{2k}) = 1$ ($k=1..4$), $C_5$ `rk = 2` (`tail = 2.65e-14`), $C_7$ `rk = 2` impossible (`tail = 0.3342 > 0`), and Kronecker non-multiplicativity all verified. |

---

## 2. Surgical Diagnoses & Polishes

### Diagnosis 1 (Surgical Gap + Fundamental Dichotomy on `Thm W25.3(a)` L85: $\psi_p$ vs $\operatorname{minrk}_{\mathbb{C}}$)
- **Exact Collapse / Unproved Point (`gen17_proposal.md`, line 85):**
  The report asserts without proof that *"$\lim_{p \to 0^+} \psi_p(G) = \operatorname{minrk}_{\mathbb{C}}(G)$."*
- **Root Mathematical Mechanism:**
  While $\limsup_{p \to 0^+} \psi_p(G) \le \operatorname{minrk}_{\mathbb{C}}(G)$ is immediate (fix a rank-$r$ fitting matrix $M$), the reverse inequality $\liminf_{p \to 0^+} \psi_p(G) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ is **non-trivial because $M = M(p)$ can diverge in norm as $p \to 0^+$**:
  - Suppose a graph $G$ admits a 1-parameter algebraic family $M(t) \in \mathcal{F}(G)$ with $\sigma_1(M(t)) \sim t$, $\sigma_{2..r-1}(M(t)) = O(1)$, $\sigma_r(M(t)) \sim t^{-L}$, and $\sigma_{>r} = 0$.
  - Choosing $t = L^{1/((L+1)p)}$ gives $\sigma_1^p + \sigma_r^p \sim (L+1) L^{-\frac{L}{L+1}}$, which is **strictly less than $2$ whenever $L > 1$** (e.g. $L = 2 \implies 1.8899 < 2$), making $\limsup_{p\to 0^+}\psi_p(G) < \operatorname{minrk}_{\mathbb{C}}(G)$!
  - Conversely, we verified **Weyl's (1949) Eigenvalue Majorization Lemma**: since $\log|\lambda_i(M)| \prec_w \log\sigma_i(M)$ and $t \mapsto e^{pt}$ is convex & increasing for **every** $p > 0$,
    $$\|M\|_{S_p}^p \;=\; \sum_{i=1}^N \sigma_i(M)^p \;\ge\; \sum_{i=1}^N |\lambda_i(M)|^p \qquad (\forall M \in \mathbb{C}^{N\times N},\; \forall p > 0),$$
    and on `C_5`, `C_7`, `C_7^c`, and `H_27`, EVERY known fitting matrix (including `I_27 - A_{H27}` with `7.6785 > 7 = minrk(H_27)`) satisfies $\|M\|_{S_p}^p > \operatorname{minrk}_{\mathbb{C}}(G)$!
- **Why This Matters for Tier-1:**
  Notice the sharp **either/or** for `psi_p` on $C_7^{\boxtimes k}$:
  - **Branch A (Minrank Collapse):** If $\psi_p(G) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ (or $\ge H_f^{\mathbb{C}}(G)$) for all $p \in (0, 1)$, then by `B8` (`Gen 1 Thm 1`, $\operatorname{minrk}_{\mathbb{C}}(C_7^{\boxtimes k}) \ge \lceil 3.5^k \rceil$), $\psi_p(C_7^{\boxtimes k})^{1/k} \ge 3.5$ is **permanently sealed** (and Haemers27 only drops below $\vartheta(H_{27}) = 9$ because $\operatorname{minrk}(H_{27}) \le 7 < 9$!).
  - **Branch B (Genuine Non-Minrank Escape):** The **ONLY** way $\psi_p(C_7^{\boxtimes k})^{1/k}$ can EVER beat `3.5` is if $\psi_p(G) < \operatorname{minrk}_{\mathbb{C}}(G)$ is actually achievable on some graph via small singular values $\sigma_i \ll 1$ (either $L > 1$ border-like scaling or $O(1)$ singular values $< 1$).
- **Optimizer Trap Warning for `W17-P1(b)`:** Because $s \mapsto s^p$ ($p \in (0, 1)$) has infinite slope at $s = 0$, random-start L-BFGS on full-rank $M$ gets severely trapped in high-rank local minima (`4.965` on $C_7$ instead of clique cover `4.106`; `11.07` on $C_7[\overline{K_2}]$ instead of `7.247`). Testing `psi_p(C_7^2)` honestly requires explicit low-rank / clique-cover initializations + factored $M = U V^*$ or IRLS continuation!

### Polish 2 (Complete 6-Line General-$k$ Proof of `Thm W25.2(a)` for $m = 3$)
To make `Thm W25.2(a)` 100% rigorous for ALL $k \ge 1$ (not just $k = 2$): let $A_i = N_{C_7^{\boxtimes k}}[u_i]$ for $\{u_1, u_2, u_3\} \in \mathcal{I}(C_7^{\boxtimes k})$, and $s_{ij} := |A_i \cap A_j| = \prod_{r=1}^k c(u_{i,r} - u_{j,r})$ with $c(0)=3, c(\pm 1)=2, c(\pm 2)=1, c(\pm 3)=0$. By inclusion–exclusion, $|A_1\cup A_2\cup A_3| \ge 7\cdot 3^{k-1} \iff s_{12} + s_{13} + s_{23} - s_{123} \le 2\cdot 3^{k-1}$:
1. If all $s_{ij} \le 2\cdot 3^{k-2}$, then $s_{12}+s_{13}+s_{23} \le 6\cdot 3^{k-2} = 2\cdot 3^{k-1}$ immediately.
2. If two pairs attain $3^{k-1}$ (say $u_2 - u_1 = \pm 2 e_a$, $u_3 - u_1 = \pm 2 e_b$), then either $a = b$ (forcing $u_3 - u_2 = \pm 3 e_a \implies s_{23} = 0$) or $a \neq b$ (forcing $s_{23} = s_{123} = 3^{k-2}$, which cancel identically).
3. If exactly one pair attains $3^{k-1}$ ($u_2 - u_1 = 2 e_a$) and another attains $2\cdot 3^{k-2}$ ($u_3 - u_1 = \pm 2 e_b \pm e_c$), then either $c = a$ (forcing $s_{23} = 2\cdot 3^{k-2}$ and $s_{123} = 3^{k-2}$, giving $3^{k-1} + 2\cdot 3^{k-2} + 2\cdot 3^{k-2} - 3^{k-2} = 2\cdot 3^{k-1}$) or $c \neq a$ (forcing $s_{23} \le 3^{k-2}$, giving $\le 2\cdot 3^{k-1}$). $\square$

### Polish 3 (Arithmetic Fix in `Thm W25.2(b)` L62)
Fix $\log_7 \vartheta(C_7) = 0.616299$ (was `0.61614`) and exact overlap base $(3\vartheta/7)^{\log_7\vartheta} = 1.242238^n$ (was `1.242129^n`).

---

## 3. Concrete Phase D Targets
1. **Resolve the $\psi_p$ vs $\operatorname{minrk}_{\mathbb{C}}$ Dichotomy (`Thm W25.3(a)'`):** Either prove $\psi_p(G) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ (or $\ge H_f(G)$) — permanently sealing $\psi_p$ on $C_7^{\boxtimes k}$ via `B8` — OR produce an explicit matrix with $\|M\|_{S_p}^p < \operatorname{minrk}_{\mathbb{C}}(G)$ and evaluate `W17-P1(a)–(b)` (`gate_harness.py` + low-rank-seeded `psi_p(C_7^2)`).
2. **Polish `Thm W25.2(a)–(b)`:** Add the 6-line general-$k$ proof of $\Phi_{\mathrm{comb}}^{(k)}(3) = 7\cdot 3^{k-1}$, fix `0.616299` / `1.242238^n`, and integrate `W17-P2(a)–(b)` (exact MILP $\Phi_{\mathrm{iso}}^{(2),(3)}$ + 10D `S_{10}` shadow/overlap audit).
3. **Prong A Tier-1 Synthesis:** Diagnose whether the `1.242238^n` forced overlap (`Thm W25.2(b)`) + `Psi_HY` exponential shadow boost (`Thm W25.1(b)`) can produce an actual upper bound beating $\vartheta(C_7)^n$ (e.g., via pairwise-shadow inclusion-exclusion or non-factorizable $U_a$ capacity bounds), clearly contrasting against `C_5^{2m}` (`sat = 1`, `Omega = 1.5`)!
