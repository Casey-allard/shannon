# Gen 5 Phase C — Surgical Obstruction Diagnosis: `@theorist-wild`

**Target:** [`gen5/wild/gen5_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/wild/gen5_proposal.md) (`#60`, Theorems W12.1–W12.4) & Phase B probes `W5-P1..P3` ([`probe_wild_g5_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle/probe_wild_g5_results.json), `#63`).  
**Independent Verification:** [`audit_gen5_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/redteam/audit_gen5_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Theorem-by-Theorem Soundness & Barrier Audit

| Claim | Verdict | Exact Technical Status |
|---|---|---|
| **Thm W12.1(1)** ($r$-Step Slice-Weight Law) | **SOUND** | Exact Chebotarev/equidistribution on $V_5^{\otimes r}$. Passes all Gen 5 sanity gates. |
| **Thm W12.1(2)** ($r$-Step Non-Abelian Covering Rigidity) | **TRUE STATEMENT, BROKEN PROOF (Line 37)** | $3\times 3$ minor fails at $r=2$ ($s=(2,3)$: $0.7705<1$) and $r\ge 4$ ($s=(2,2,2,2)$: $0.9091<1$). **Exact 4-line inductive repair provided in §2 below.** |
| **Thm W12.2** ($r\ge 2$ Holonomy Barrier) | **SOUND** | Confirmed by `W5-P2` on `S5` (`-0.0819 >= -0.0999`, `3mode_min = 1.1128`) and `S5_lin` (`-0.0563`, `3mode_min = 1.1084`). |
| **Thm W12.3** ($r$-Step Transverse-Variance Explosion, $B_{\mathrm{trans}} = 2.540958$) | **SOUND AS VARIANCE LOWER BOUND; BLOCKED FOR EXTENSIVE CONTRADICTION** | Formula verified (`2.54095759`). `W5-P1` breaks Gen 4's `q=6, d=3` (`1.0000 -> 0.854` at $r=2$!), and `emp_Var < V_pred` on `(4,2),(5,2),(6,3)` is consistent because those graphs are non-tight (`ratio = 0.65..0.85 < 1`), while near-tight `(6,4)` (`0.99996`) obeys `0.6232 >= 0.5456`. **HOWEVER, variance alone NEVER contradicts $\lambda_{\max} \le \vartheta(C_7)^r$ (see §3).** |
| **Thm W12.4** (Nonlinear Galois-2/3 Laws in $\mathbb{Z}[\alpha]$) | **SOUND, BUT IMPLIED BY BOCHNER LP** | Exact zones ($Z_3: n_1=0$) verified in `W5-P3` (beats lower bound by `3x–17x`). **HOWEVER, `W5-P3` confirms Bochner LP already satisfies Galois-2/3 on 4/4 graphs to `<= 3.5e-14` (see §4).** |

---

## 2. Surgical Obstruction #1: Proof Gap in Theorem W12.1(2) & Exact 4-Line Repair

### Minimal Counterexample to Line 37
Line 37 of `gen5/wild/gen5_proposal.md` claims:
> *"Repeating the $3\times 3$ minor $M_H[\{x,y,z\}]$ for all $s \in \{0,\pm 2, \pm 3\}^r$ yields $M_H[(x,i),(x+s,j)] = 0$ for all $i \neq j$."*

**This is FALSE for the $3\times 3$ minor test already at $r = 2$ and for pure $+2$-shifts at $r = 4$** (verified in `audit_gen5_phase_a.py`):
- At $r = 2$, $s = (2, 3) = (2, 0) + (0, 3)$:
  $$g^*(2)^2 + g^*(3)^2 \;=\; 0.801938^2 + 0.356896^2 \;=\; \mathbf{0.770479} \;<\; 1,$$
  so the $3\times 3$ minor $\begin{pmatrix}1 & g^*(2) & 0 \\ g^*(2) & 1 & g^*(3) \\ 0 & g^*(3) & 1\end{pmatrix}$ has $\lambda_{\min} = 1 - \sqrt{0.770479} = +0.122231 > 0$ — **already strictly PD even when $(x,i)$ and $(x+s,i)$ are non-adjacent!**
- At $r = 4$, pure $+2$-shift $s = (2,2,2,2) = (2,2,2,0) + (0,0,0,2)$:
  $$g^*(2)^6 + g^*(2)^2 \;=\; \mathbf{0.909081} \;<\; 1 \quad (\lambda_{\min} = +0.046543 > 0).$$

### Root Mathematical Mechanism
For any 2-step decomposition $s = s_1 + s_2$, the $3\times 3$ minor forces an intra-sheet edge ONLY when $M_{\mathrm{Lov}}(s_1)^2 + M_{\mathrm{Lov}}(s_2)^2 > 1$. Because $g^*(2) < 1$ and $g^*(3) < 1$, this inequality fails for every mixed $(2,3)$-shift ($r \ge 2$) and every shift of Hamming weight $\ge 4$.

### Exact 4-Line Repair (Makes Theorem W12.1(2) 100% Airtight for ALL $r \ge 1$)
1. **Base case ($\|s\|_0 = 1$ + gauge fixing):** Apply Gen 4 Theorem W10.1 along each coordinate fiber $e_j$ to keep all weight-1 shifts $\pm 2e_j, \pm 3e_j$ intra-sheet. Since $2 g^*(2)^2 = 1.286208 > 1$, the $3\times 3$ minor DOES force $(2e_j)$ and $(2e_\ell)$ to commute, fixing a single global product gauge $V(H) = \mathbb{Z}_7^r \times [q]$ in which every cross-sheet weight $c(s) := \sum_{x \in \mathbb{Z}_7^r} \sum_{i \neq j} M_H[(x,i),(x+s,j)] \ge 0$ satisfies $c(s) = 0$ for all $\|s\|_0 \le 1$.
2. **Sheet-Gram non-positivity on $X_{\mathrm{Lov}}^{\otimes r}$ zero modes:** For every $\omega \in \mathbb{Z}_7^r \setminus \{0, \pm 3\}^r$ (where $\widehat{M_{\mathrm{Lov}}^{\otimes r}}(\omega) = 0$), the $q\times q$ sheet-Gram matrix $D_{ij}(\omega) := (\mathbf{v}_\omega^{(i)})^* M_H \mathbf{v}_\omega^{(j)} \succeq 0$ satisfies $D(\omega)\mathbf{1}_q = 0$ (since $M_H$ lifts $M_{\mathrm{Lov}}^{\otimes r}$). Hence $\sum_{i \neq j} D_{ij}(\omega) = -\operatorname{Tr}(D(\omega)) \le 0$, i.e.,
   $$\sum_{s \in \{0,\pm 2,\pm 3\}^r \setminus \{0\}} c(s) \cos\!\left(\tfrac{2\pi\,\omega\cdot s}{7}\right) \;\le\; 0 \qquad \forall\, \omega \notin \{0, \pm 3\}^r.$$
3. **Induction on Hamming weight $w = \|s\|_0 \ge 2$:** Fix any $I \subseteq [r]$ with $|I| = w \ge 2$, choose any two indices $\{j, \ell\} \subset I$, and define the nonnegative dual test weight:
   $$W_I(\omega) \;:=\; \mathbf{1}\!\big[\omega_j, \omega_\ell \in \{\pm 1\},\; \omega_{I\setminus\{j,\ell\}} = 0\big] \prod_{i \notin I} \big(1 + 2c_1 \cos(\tfrac{2\pi \omega_i}{7})\big) \;\ge\; 0.$$
   Every $\omega \in \operatorname{supp}(W_I)$ has $\omega_j \in \{\pm 1\} \implies \omega \notin \{0, \pm 3\}^r$, so $\sum_s c(s)\widehat{W}_I(s) \le 0$.
4. **Exact support isolation + strict positivity:** Since $\sum_{\omega_i} (1+2c_1\cos(2\pi\omega_i/7))\cos(2\pi\omega_i s_i/7) = 0$ for $s_i \in \{\pm 2, \pm 3\}$ and $= 7$ for $s_i = 0$, we have $\widehat{W}_I(s) = 0$ whenever $\operatorname{supp}(s) \not\subseteq I$. By the induction hypothesis, $c(s) = 0$ whenever $\operatorname{supp}(s) \subsetneq I$. Finally, for **every** $s$ with $\operatorname{supp}(s) = I$,
   $$\widehat{W}_I(s) \;=\; 7^{r-w} \cdot 4\cos\!\left(\tfrac{2\pi s_j}{7}\right)\cos\!\left(\tfrac{2\pi s_\ell}{7}\right) \;\ge\; 7^{r-w}\cdot 0.198062 \;>\; 0$$
   (both $\cos(4\pi/7) < 0$ and $\cos(6\pi/7) < 0$, so their product is strictly positive!). Since $c(s) \ge 0$, this forces $c(s) = 0$ for all $\operatorname{supp}(s) = I$. $\blacksquare$ *(Exhaustively verified on $r=2,3$ in `audit_gen5_phase_a.py`!)*

---

## 3. Surgical Obstruction #2: Why Theorem W12.3 ($B_{\mathrm{trans}} = 2.541$) Alone Cannot Contradict $\vartheta(H) = \vartheta(C_7)^r$

### Minimal Counterexample
Consider the **disconnected-sheet clique-fiber blowup** $H_r := C_7^{\boxtimes r} \boxtimes K_q$ ($p_0 = 0$, $d = 0$, zero cross-fiber edges, intra-fiber cliques).
- $M_H = M_{\mathrm{Lov}}^{\otimes r} \otimes I_q$ is **100% feasible and tight**: $\vartheta(H_r) = \vartheta(C_7)^r = 3.317667^r$ for ALL $r \ge 1$.
- Its transverse eigenvalues on $\mathcal{V}_\perp$ are the eigenvalues of $M_{\mathrm{Lov}}^{\otimes r}$ (multiplicity $q-1$), so $\operatorname{Var}_{\mathcal{V}_\perp}(M_H) = B_{\mathrm{trans}}^r - 1 = 2.540958^r - 1$ — strictly **larger** than W12.3's lower bound $\frac{1-p_0}{q-1}(B_{\mathrm{trans}}^r - 1)$ by a factor of $(q-1)$ — and yet **zero contradiction occurs**!

### Root Mathematical Mechanism
Every feasible primal Lovász matrix $M_H \succeq 0$ ($\operatorname{diag}(M_H) = 1$, $M_H = 0$ on $E(H)$) satisfies the exact deterministic spectral ceiling
$$\lambda_{\max}(M_H|_{\mathcal{V}_\perp}) \;\le\; \lambda_{\max}(M_H) \;\le\; \vartheta(H) \;=\; \vartheta(C_7)^r \;=\; \mathbf{3.317667^r}$$
(proof: for any unit $u$, $Z = D_u M_H D_u$ has $Z \succeq 0$, $\operatorname{Tr}(Z) = 1$, $Z = 0$ on $E(H)$, so $u^T M_H u = \operatorname{Tr}(J Z) \le \vartheta(H)$).  
Meanwhile, W12.3's Frobenius / second-moment variance bound gives only
$$\lambda_{\max}(M_H|_{\mathcal{V}_\perp}) \;\ge\; 1 + \operatorname{Var}_{\mathcal{V}_\perp}(M_H) \;=\; \Omega\!\big(B_{\mathrm{trans}}^r\big) \;=\; \Omega\!\big(\mathbf{2.540958^r}\big).$$
Because $g^*(2) = 0.8019 < 1$ and $g^*(3) = 0.3569 < 1$, we ALWAYS have $B_{\mathrm{trans}} = 1 + 2g^*(2)^2 + 2g^*(3)^2 < 1 + 2g^*(2) + 2g^*(3) = \vartheta(C_7)$, so **$2.541^r < 3.318^r$ for every $r \ge 1$**. Thus a Frobenius variance lower bound on $M_H|_{\mathcal{V}_\perp}$ ALONE can NEVER produce a contradiction without an independent upper bound on $\lambda_{\max}(M_H|_{\mathcal{V}_\perp})$ (or a mechanism that forbids $M_H|_{\mathcal{V}_\perp}$ from concentrating on the $\omega = 0$ DC mode $\mathbf{1}_{7^r} \otimes \mathcal{V}_\perp$!).

---

## 4. Surgical Obstruction #3: Bochner/MacWilliams Collapse of Theorem W12.4 (`@red-team` Lemma R-PolyCollapse)

`W5-P3` confirmed that on **4/4 graphs** (`C_7^2, C_7^3, (C_7^c)^2, (C_7^c)^3`), the continuous Bochner LP optimum already satisfies Galois-2 and Galois-3 to `8.88e-16 .. 3.49e-14`.

**Exact 3-Line Proof (`Lemma R-PolyCollapse`):** For ANY continuous Bochner-feasible nonnegative spectrum $p(\omega) \ge 0$ whose inverse Fourier transform $A(v)$ vanishes on edges $\{0,\pm 1\}^d \setminus \{0\}$, Parseval gives for ALL $t \in \mathbb{C}$:
$$P(t) \;:=\; \sum_{\omega \in \mathbb{F}_7^d} \widehat{\Phi_d^{(t)}}(\omega)\,p(\omega) \;=\; \sum_{v \in \mathbb{F}_7^d} \Phi_d^{(t)}(v)\,A(v) \;=\; \Phi_d^{(t)}(0)\,A(0) \;=\; 1 \quad\text{(constant in } t\text{)}.$$
Evaluating at $t = \alpha_1, \alpha_2, \alpha_3$ proves that ALL continuous consequences of Theorem W12.4 are **algebraically implied by the continuous Bochner LP** (and hence cannot break $\vartheta(C_7)$ without adding integrality or $\mathfrak{p}$-adic constraints).

---

## 5. Concrete Phase D Patch & Mutation Targets

1. **Mandatory Patch (Banks Tier 2 Theorem W12.1(2)):** Replace line 37's broken $3\times 3$ minor argument with `@red-team`'s 4-line inductive repair (§2) so $r$-step non-Abelian covering rigidity is 100% rigorous for ALL $r \ge 1$.
2. **Primary Mutation Target (Close the `W5-P1` `q=6, d=3` Mechanism!):** `W5-P1` proved that $r = 2$ **actually crushes** Gen 4's `q=6, d=3` barrier (`1.00000 -> 0.8536`, and `(4,2): 0.706`, `(5,2): 0.651`), while `(6,4)` stayed at `0.99996`! Explain analytically WHY `(6,3)` broke at $r = 2$ while $C_7^{\boxtimes 2} \boxtimes K_6$ and `(6,4)` did not:
   - On $C_7^{\boxtimes r} \boxtimes K_q$, $\lambda_{\max}(M_H|_{\mathcal{V}_\perp}) = \vartheta(C_7)^r$ is achieved on the **DC subspace $\mathbf{1}_{7^r} \otimes \mathcal{V}_\perp$**;
   - On a **connected / expanding** $d$-regular $q$-blowup, cross-fiber edges (where $M_H = 0$) **kill or strictly damp the DC subspace $\mathbf{1}_{7^r} \otimes \mathcal{V}_\perp$** via the cross-fiber spectral gap $\lambda_2(A_{\mathrm{cross}})$!
   - **Concrete target:** Prove a **spectral-gap / DC-damping upper bound** on $\lambda_{\max}(M_H|_{\mathcal{V}_\perp})$ (or a **coupled DC + transverse variance contradiction** as a function of $(q, d, \lambda_2(A_{\mathrm{cross}}), r)$) that vanishes on $C_7^{\boxtimes r} \boxtimes K_q$ (`d = 0`), predicts the exact `d/q` phase transition between `(6,3)` (`0.854`) and `(6,4)` (`0.99996`), and determines whether an **extensive** rate drop $e^{-\varepsilon r}$ occurs for fixed $d/q < 1$ as $r \to \infty$!
3. **Theorem W12.4 Closure:** Formally note `Lemma R-PolyCollapse` (`W5-P3` 4/4 confirmation) and either retire pure continuous Galois-2/3 as a Bochner consequence or pivot to an **integral / combinatorial** non-Bochner coupling.
