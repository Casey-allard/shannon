# Generation 17 Phase D — Track Wild (Repair, Proof Closure & Tier-1 Synthesis)

**Standalone Verifier:** [`verify_gen17_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/wild/verify_gen17_phase_d.py) (**`0.08s`**, single-threaded, `2 GiB`, `-u -W error`, **exit `0`**, zero warnings, zero oracle imports).  
**Integrated Audits:** [`gen17/redteam/diagnosis_wild.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/redteam/diagnosis_wild.md) (`#264`) and [`gen17/oracle/probe_wild_g17_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_wild_g17_results.json) (`#266`).

---

## 1. Zero-Computer Resolution of `#264` Gap 1 — `Lemma W25.3(Minor)` & `Thm W25.3(a)'`

To resolve `#264` Diagnosis 1 (whether $L > 1$ border-like singular-value degenerations can push $\psi_p(G)$ below $\operatorname{minrk}_{\mathbb{C}}(G)$ as $p \to 0^+$), we prove a general lower-triangular minor identity that completely settles **all odd cycles $C_{2k+1}$ ($k \ge 2$)** and lifts to $C_7^{\boxtimes 2}$.

### Lemma W25.3(Minor) (General-Graph Block Lower-Triangular Minor Identity)
Let $G$ be any graph, $u \sim v$ any edge, $S_0 \subseteq V(G) \setminus (N[u] \cap N[v])$ any independent set, and $M \in \mathcal{F}(G)$ any complex fitting matrix ($M_{w,w} = 1$, $M_{w,w'} = 0$ on non-edges). Partition $S_0 = S_u \sqcup S_v \sqcup S_{\mathrm{iso}}$ where $S_u := S_0 \cap N(u)$, $S_v := S_0 \cap N(v)$, $S_{\mathrm{iso}} := S_0 \setminus (N(u) \cup N(v))$, and set ordered index lists of length $r_0 := |S_0| + 1$:
$$I := S_u \sqcup \{u\} \sqcup S_v \sqcup S_{\mathrm{iso}}, \qquad J := S_u \sqcup \{v\} \sqcup S_v \sqcup S_{\mathrm{iso}}.$$
Then $M_{I, J}$ is **strictly lower-triangular** with diagonal $(1, \dots, 1,\; M_{u,v},\; 1, \dots, 1)$:
- Row $w \in S_u$: $M_{w, w'} = \delta_{w, w'}$ on $S_0$, and $M_{w, v} = 0$ because $w \in N(u) \setminus (N[u] \cap N[v]) \implies w \notin N[v]$.
- Row $u$: $M_{u, v}$ sits on the diagonal, and $M_{u, w'} = 0$ for all $w' \in S_v \cup S_{\mathrm{iso}}$ since $w' \notin N[u]$.
- Rows $S_v \cup S_{\mathrm{iso}}$: $M_{w, w'} = \delta_{w, w'}$ on $S_0$ (all nonzero entries in column $v$ lie strictly below the diagonal).

Consequently, by compound-matrix interlacing:
$$\det(M_{I, J}) \;\equiv\; M_{u, v} \quad\implies\quad \prod_{j=1}^{|S_0| + 1} \sigma_j(M) \;=\; \sigma_1\!\Big(\bigwedge^{|S_0| + 1} M\Big) \;\ge\; |M_{u, v}|. \qquad \square$$

*(Algebraic link to `#264` Diagnosis 1: if $s$ singular values scale as $t \ge 1$ and one decays as $t^{-L}$, then $\min_{x \ge 1} (s x + x^{-L}) < s + 1 \iff L > s$, which forces $\prod_{j=1}^{s+1} \sigma_j \sim t^{s - L} \to 0$. Any uniform minor bound $\prod_{j=1}^{r_0} \sigma_j \ge T$ therefore eliminates **all** $L > s$ border degenerations below rank $r_0$ simultaneously!)*

### Theorem W25.3(a)' (Exact Limit & Unconditional All-$p$ Barrier for All Odd Cycles $C_{2k+1}$, $k \ge 2$)
Let $G$ have $N$ vertices, max degree $\Delta \ge 1$, and $r_e(G) := \min_{u \sim v} (\alpha(G \setminus (N[u] \cap N[v])) + 1)$. For any $M \in \mathcal{F}(G)$, let $T := \max_{u \sim v} |M_{u, v}|$ and split at any $T_0 > 0$:
1. **Case 1 ($T \le T_0$):** Every row and column of $M$ has $\ell_1$-norm $\le 1 + \Delta T_0$, so $\|M\|_{\mathrm{op}} \le 1 + \Delta T_0$. For $p \in (0, 1)$, concavity of $x \mapsto x^p$ on $[0, 1 + \Delta T_0]$ and $\sum_j \sigma_j \ge |\operatorname{Tr}(M)| = N$ give $\|M\|_{S_p}^p \ge N (1 + \Delta T_0)^{p - 1}$.
2. **Case 2 ($T \ge T_0$):** By `Lemma W25.3(Minor)` and $r_e(G)$-term AM–GM, $\|M\|_{S_p}^p \ge \sum_{j=1}^{r_e(G)} \sigma_j^p \ge r_e(G) T_0^{p / r_e(G)}$.

Therefore, for **every** $p \in (0, 1)$:
$$\psi_p(G) \;\ge\; \sup_{T_0 > 0} \min\!\Bigl(N(1 + \Delta T_0)^{p - 1},\;\; r_e(G)\, T_0^{\frac{p}{r_e(G)}}\Bigr).$$

**Immediate Zero-Computer Consequences (verified to `< 2e-15` in `verify_gen17_phase_d.py`):**
1. **Exact Limit for All Odd Cycles $C_{2k+1}$ ($k \ge 2$):** Here $N = 2k+1$, $\Delta = 2$, and $C_{2k+1} \setminus \{u, v\} = P_{2k-1}$ has $\alpha = k$, so $r_e(C_{2k+1}) = k + 1 = \operatorname{minrk}_{\mathbb{C}}(C_{2k+1})$ (explicitly $I = \{0, 1, 3, 5, \dots, 2k-1\}$, $J = \{0, 2, 3, 5, \dots, 2k-1\}$ gives $\det(M_{I,J}) \equiv M_{1,2}$). Choosing $T_0 = \frac{k}{2(k+1)}$ yields $1 + 2T_0 = \frac{2k+1}{k+1}$, hence:
   $$\psi_p(C_{2k+1}) \;\ge\; \min\!\Bigl((k+1)\Big(\frac{2k+1}{k+1}\Big)^p,\;\; (k+1)\Big(\frac{k}{2(k+1)}\Big)^{\frac{p}{k+1}}\Bigr) \;\xrightarrow{\;p \to 0^+\;}\; k + 1 \;=\; \operatorname{minrk}_{\mathbb{C}}(C_{2k+1}),$$
   proving rigorously $\lim_{p \to 0^+} \psi_p(C_{2k+1}) = k + 1 = \operatorname{minrk}_{\mathbb{C}}(C_{2k+1})$ for **all** $k \ge 2$!
2. **Unconditional All-$p$ Barrier Beating BOTH $\vartheta(C_7)$ AND $3.5$:**
   - On $C_7$ ($k = 3$): closed-form $T_0 = 1/2$ for $p \in (0, 1/2]$ gives $\min(7 \cdot 2^{p-1}, 4 \cdot 2^{-p/4}) > 3.5$ ($\ge 3.6680$ on Case 2), and $T_0 = 1$ for $p \in [1/2, 1)$ gives $\min(7 \cdot 3^{p-1}, 4) = 4.0000$; optimizing $T_0(p)$ gives:
     $$\inf_{p \in (0, \infty)} \psi_p(C_7) \;\ge\; \mathbf{3.874341 \;>\; 3.5 \;>\; \vartheta(C_7) = 3.317667}$$
     (similarly $\inf_{p > 0} \psi_p(C_5) \ge \mathbf{2.855198 > \sqrt{5}}$ and $\inf_{p > 0} \psi_p(C_9) \ge \mathbf{4.885431 > \vartheta(C_9)}$).
3. **Lift to $C_7^{\boxtimes 2}$:** For BOTH edge orbits of $C_7^{\boxtimes 2}$ (`wt1`: $|N[u]\cap N[v]|=6$; `wt2`: $|N[u]\cap N[v]|=4$), an explicit translate of the 10-point independent set $S_2$ avoids $N[u] \cap N[v]$, proving $r_e(C_7^{\boxtimes 2}) = 11 = \alpha(C_7^{\boxtimes 2}) + 1$! This gives rigorously $\liminf_{p \to 0^+} \psi_p(C_7^{\boxtimes 2}) \ge \mathbf{11}$ (`root >= sqrt(11) = 3.316625`) and $\inf_{p > 0} \psi_p(C_7^{\boxtimes 2}) \ge \mathbf{10.923728}$ (`root >= 3.305106`).

### Oracle `W17-P1(a)–(b)` Verdict & Honest Scope on the $\psi_p$ vs $\operatorname{minrk}_{\mathbb{C}}$ Dichotomy
- **`W17-P1(a)` (`lab_harness.py` `G1..G4` + Complement Lock):** **`ALL_PASS = True`** at both $p = 0.05$ and $p = 0.10$ (`H27 = 7.678464 < 9`, `H27 * S27 = 49.5879 >= 27`, `C7 * C7c = 12.7811 >= 7`).
- **`W17-P1(b)` (Deep Non-PSD Global Optimization + `#264` Gap-1 Stress Test):** Across `40+` real/complex IRLS + analytic-SVD L-BFGS-B starts (`p in {0.02, 0.05, 0.10, 0.25}`), **zero** non-PSD matrices beat the clique-cover floor on $C_7$ (`3*2^p + 1`), $C_7[\overline{K_2}]/2$ (`3.5*2^p`), or $C_7^{\boxtimes 2}$ (`7*4^p + 7*3^p` via the explicit 14-clique cyclic partition `Q4_k = {(2k+dx, k+dy)}`, `Q3_k = {(2k+3,k),(2k+4,k),(2k+4,k+1)}`, giving root `3.7884 < 4.0419` at `p = 0.02` — strictly submultiplicative, still `> 3.5`), and **zero** Gap-1 violations occur on `C_5, C_7, C_7^c` down to `p = 0.001`.
- **Exact Status of Branch A vs Branch B:** For $C_{2k+1}$, `Thm W25.3(a)'` proves **Branch A** ($\lim_{p\to 0^+}\psi_p(C_{2k+1}) = \operatorname{minrk}_{\mathbb{C}}(C_{2k+1})$) with zero computer. For general graphs where $\operatorname{minrk}_{\mathbb{C}}(G) > r_e(G)$ (such as $C_7^{\boxtimes k}$ for $k \ge 2$), `Lemma W25.3(Minor)` rigorously seals $\liminf_{p\to 0^+}\psi_p(G) \ge \min(|V(G)|/2, r_e(G))$ (giving `>= 11` on $C_7^{\boxtimes 2}$), while the full general conjecture $\liminf_{p\to 0^+}\psi_p(G) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ remains open in full generality; however, `Thm W25.3(a)'` + `W17-P1(b)` decisively close $\psi_p$ as a Tier-1 route on $C_7^{\boxtimes k}$ (Park Prong B — no further $\psi_p$ compute).

---

## 2. Polished `Thm W25.2(a)–(b)'`, Oracle `W17-P2(a)–(b)`, & `C_5^{2m}` Calibration

### Polish 1 — Complete 6-Line General-$k$ Proof of `Thm W25.2(a)` ($m = 3$)
For any independent triple $\{u_1, u_2, u_3\} \in \mathcal{I}(C_7^{\boxtimes k})$, let $A_i := N_{C_7^{\boxtimes k}}[u_i]$ and $s_{ij} := |A_i \cap A_j| = \prod_{r=1}^k c(u_{i,r} - u_{j,r})$ where $c(0)=3, c(\pm 1)=2, c(\pm 2)=1, c(\pm 3)=0$. By inclusion–exclusion, $|A_1 \cup A_2 \cup A_3| \ge 7\cdot 3^{k-1} \iff s_{12} + s_{13} + s_{23} - s_{123} \le 2\cdot 3^{k-1}$:
1. If all $s_{ij} \le 2\cdot 3^{k-2}$, then $s_{12} + s_{13} + s_{23} \le 6\cdot 3^{k-2} = 2\cdot 3^{k-1}$.
2. If two pairs attain $3^{k-1}$ (say $u_2 - u_1 = \pm 2 e_a$, $u_3 - u_1 = \pm 2 e_b$), then either $a = b$ (forcing $u_3 - u_2 = \pm 3 e_a \implies s_{23} = 0$) or $a \neq b$ (forcing $s_{23} = s_{123} = 3^{k-2}$, cancelling identically).
3. If exactly one pair attains $3^{k-1}$ ($u_2 - u_1 = 2 e_a$) and another attains $2\cdot 3^{k-2}$ ($u_3 - u_1 = \pm 2 e_b \pm e_c$), then either $c = a$ (forcing $s_{23} = 2\cdot 3^{k-2}, s_{123} = 3^{k-2} \implies 3^{k-1} + 2\cdot 3^{k-2} + 2\cdot 3^{k-2} - 3^{k-2} = 2\cdot 3^{k-1}$) or $c \neq a$ (forcing $s_{23} \le 3^{k-2}$, total $\le 2\cdot 3^{k-1}$). $\square$

### Polish 2 — Exact Arithmetic Fix (`#264` Polish 3) & `Psi_HY`-Boosted Overlap Base
- Exact cliff exponent: $\gamma := \log_7 \vartheta(C_7) = \mathbf{0.616299}$ (fixing Phase A's `0.61614`).
- Exact unconditional linear overlap base (`Thm W25.2(b)`): $(3\vartheta/7)^{\gamma} = \mathbf{1.242238^n}$ (fixing `1.242129^n`).
- For bounded-fiber cliff regimes where `Thm W25.1(b)` supplies $|B_a| \ge \Psi_{\mathrm{HY}}(1)^k = 2.368904^k$ (`+12.27%` base boost over $(7/\vartheta)^k = 2.109916^k$), the forced overlap base strengthens to $(3\vartheta/7)^{\gamma} \cdot (\Psi_{\mathrm{HY}}(1)/(7/\vartheta))^{1-\gamma} = \mathbf{1.298669^n}$ (and $(3\vartheta/7)^n = \mathbf{1.421857^n}$ for singleton fibers).

### Oracle `W17-P2(a)–(b)` Integration
1. **Exact Vertex-Isoperimetric Profile (`W17-P2(a)`):**
   - $C_7^{\boxtimes 2}$ ($m=1..10$, 100% OPTIMAL): **`9, 15, 21, 25, 31, 35, 40, 43, 45, 49`**.
   - $C_7^{\boxtimes 3}$ ($m=1..4$ exact B&B OPTIMAL; $m=5..10$ verified UBs): **`27, 45, 63, 75`** (`= 3 * Phi_iso^{(2)}(1..4)`!), then `93, 105, 117, 125 ({0,2}^3), 135, 147`. The `{0,2}^d` subcube attains $\Phi_{\mathrm{iso}}^{(d)}(2^d) \le 5^d$ (`25, 125`).
   - **Asymptotic Crossover:** While `Lov_quad` beats `Psi_HY^d` for moderate $m$ at small $d$ (`d=2, m>=2`; `d=3, m>=3`), at fixed $m = 1$ (cliff regime) `Psi_HY(1)^k = 2.368904^k` strictly beats `Lov_quad` (`\gamma_2^{-1}(7/\vartheta)^k = 1.247 \cdot 2.109916^k`) for **every $k \ge 2$** (`5.612 vs 5.404` at $k=2$; `13.294 vs 11.615` at $k=3$; `176.72 vs 109.99` at $k=6$), with exponential ratio `1.122748^k`.
2. **10D `S_{10}(134,753)` Prefix-Cliff Audit (`W17-P2(b)`):**
   - Contiguous `S_{10}` (`t=6, k=4`) has `sat = 0.6277, max_f = 55` solely due to its `5+5` block construction artifact (mirroring `C_5^4` block `sat = 0.2000`).
   - Under the **balanced interleaved cliff split `[0,5,1,6,2,7]|[3,8,4,9]` (`t=6, k=4`)**, `S_{10}` snaps immediately to **`95.85%` combinatorial shadow tightness** (`0.03710 vs 0.03556`), **`98.30%` uncovered saturation** (`94.86%` exact `S_a == U_a`, `mean|U_a| = 1.198`), `max_f = 6`, and **$\Omega = 27.02$ (`3.92x` the `W25.2(b)` floor `6.886`)**!

---

## 3. Tier-1 Synthesis & Calibration Barrier for Prong A (`Prop W25.2(cal)`)

### Proposition W25.2(cal) (Exact $C_5^{\boxtimes 2m}$ Interleaved Cliff Calibration — Sealing Scalar Overlap Alone)
On $C_5^{\boxtimes 2m}$ (which attains $\Theta(C_5) = \vartheta(C_5) = \sqrt{5}$ with zero gap!), the interleaved Shannon code $S_{\mathrm{int}}^{(m)} := \{(a, 2a \bmod 5) : a \in \mathbb{Z}_5^m\} \subset C_5^{\boxtimes 2m}$ at the exact prefix cliff $t_* = k = m = \frac{1}{2}(2m)$ satisfies identically for **every** $m \ge 1$ (verified for $m = 1, 2, 3$):
1. $|S_{\mathrm{int}}^{(m)}| = 5^m = \vartheta(C_5)^{2m}$, $f(a) \equiv 1$, $|B_a| \equiv 3^m$, and $U_a = \{2a\}$ (**`sat = 1.000000` identically**!);
2. **Exact Exponential Neighbor-Shadow Overlap:**
   $$\Omega_m\bigl(S_{\mathrm{int}}^{(m)}\bigr) \;=\; \frac{(3^m - 1)\, 3^m}{5^m - 1} \;\sim\; \Bigl(\frac{9}{5}\Bigr)^m \;=\; \mathbf{1.341641^n} \;>\; \mathbf{1.242238^n} \;\text{($C_7$ linear floor)}!$$

### Razor-Sharp Tier-1 Diagnosis for Prong A
1. **Why Scalar Overlap + Pairwise Bonferroni CANNOT Beat $\vartheta(C_7)^n$:** Because $S_{\mathrm{int}}^{(m)} \subset C_5^{\boxtimes 2m}$ simultaneously attains `sat = 1.000`, `|S| = TH5^n`, AND exponential overlap `1.341641^n`, **no** inequality depending solely on scalar shadow sizes $|B_a|$, scalar saturation `sat`, or 2-body Bonferroni overlaps can prove $\Theta(C_7) < \vartheta(C_7)$ without failing Gate `G1` on $C_5^{\boxtimes 2m}$!
2. **The Exact Structural Separation Between $C_7^{\boxtimes n}$ and $C_5^{\boxtimes 2m}$:** On $C_5^{\boxtimes 2m}$, exact `sat = 1` at `Omega ~ 1.3416^n` succeeds **ONLY because** $\log_5 \vartheta(C_5) = 1/2 \in \mathbb{Q}$ permits **coordinate-wise product factorization** of every uncovered set $U_a = \prod_{i=1}^m (\mathbb{Z}_5 \setminus \bigcup_{b_i \sim a_i} N_{C_5}[2b_i]) = \prod_{i=1}^m \{2a_i\}$. On $C_7^{\boxtimes n}$, $\log_7 \vartheta(C_7) \approx 0.616299 \notin \mathbb{Q}$ forbids any fixed-block product factorization! Thus, turning Prong A into a Tier-1 bound requires an **anti-factorization / Fourier-alignment obstruction** on the multi-body intersection $U_a = \bigcap_{b \sim a} B_b^c$ — which directly bridges Track Wild's non-factorizable prefix-cliff shadow wall (`Thm W25.1 + W25.2`) to Track Fourier's `Thm G51` near-Lovász sumset/anti-concentration dichotomy!
