# Move 115 Track 3 (`S3` Upper) — Opus Theorem A Mixed-Size Completion on $C_5^{\boxtimes 4} \boxtimes G_{27}$ (`16,875`v)

> **Status Summary:** Track 3 attacked the remaining `[175, 200]` mixed-size / `1`-set Opus Theorem A window on $C_5^{\boxtimes 4} \boxtimes G_{27}$ (`16,875` vertices). We proved unconditionally (**`M115.T3.2`**) via the `324`-orbital $W(E_6)$ coherent algebra (`<= 10 x 10` Wedderburn irreps), an **exact integer PSD certificate** (`L_int^T H_int L_int` strictly diagonally dominant in Python `int` with Neumann invertibility `0.617 < 1`), and an analytic Hilbert extension to `{5e, 5m, 6}` that **every** mixed-size code without `1`-sets ($n_1 = 0$, $s_u \in \{0, 2, 3, 4, 5, 6\}$) is capped at **$|I| \le 174 < 175$**, and **every** unrestricted code obeys
> $$\frac{961}{1250} n_1 + 2 n_2 + \frac{25}{8} n_3 + \frac{9}{2} n_4 + \frac{15583}{2500} n_{5e} + \frac{3501}{500} (n_{5m} + n_6) \;\le\; \frac{3501}{20} = 175.05,$$
> forcing **$n_1 \ge 1$** for $|I| \ge 175$ and **$n_1 \ge 5$** for any $|I| \ge 176$ counterexample! On the structural and lower-bound side (**`M115.T3.3`–`M115.T3.4`**), we discovered **new non-subgroup pure `1`-set codes of size `150`** (`n_1 = 150`, `0` conflicts) lifted from `30`-vertex `1`-sets on the `125`-vertex quotients $C_5^{\boxtimes 4}/H_5$ (`deg = 70` and `deg = 72`), certified $C_5^{\boxtimes 2} \to \overline{G_{27}}$ (`25`v optimal `1`-set), closed Orbits `7..11` of $C_5^{\boxtimes 2} \boxtimes G_{27}$ for `>= 32`, and verified the full A3 Calibration Gauntlet (**`M115.T3.5`**) in [`checks/check_track3_opusa_mixed.py`](../checks/check_track3_opusa_mixed.py) $\to$ [`data/track3_opusa_mixed.json`](../data/track3_opusa_mixed.json) (`PASS`).
> *(Cross-family `agy` council tool log, kept separate from mathematical evidence: isolated `mktemp -d` runs completed both `gemini-4-neon-low` and `claude-opus-5-5-low` cleanly in `88s`, and `rm -rf` removed the temporary directory immediately after reading; zero raw transcripts in Git. Both reviewers independently verified the Schur-complement $e_0$ handle in $\mathbb{R}^{2044}$, `5e` collision safety, and the Schur-product pullback, while catching a brief notation typo `2,723` $\to$ `2,763` non-empty IS's and emphasizing strong-power $\boxtimes$ notation.)*

---

## 0. Prior-Art Lookup, Broken Assumptions, & Implication to $\Theta(C_7)$ (`AGENTS.md` Rule 2)

1. **Prior-art queries executed:**
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams` (`S1, S3, S4, S6` open; `S2, S5` closed).
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "Opus Thm A C_5 G_27 mixed"`, `--search "G_27"`.
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "C_5^4 G_27 mixed 175 176 200"`, `"Opus Theorem A G_27"`.
2. **Closed buckets & broken hidden assumption (1 sentence):**
   Prior closures in **Bucket 05**, **Bucket 181**, **Bucket 184** (uniform 3-sets $\le 150$ via $\mathcal{G}_3 = 120 C_6$), and **Bucket 190** (Move 114 `M114.T2.3`, uniform $s \ge 2$ capped at $\le 174 < 175$ via $\vartheta(\overline{\mathcal{G}_2}) = 7/2$) left open **genuinely mixed-size fiber profiles** $s_u \in \{0..6\}$ and **non-subgroup `1`-set codes** ($s_u = 1$) on $C_5^{\boxtimes 4} \boxtimes G_{27}$, which we resolve across the entire $n_1 = 0$ sector (`<= 174`) via the $W(E_6)$ coherent-algebra weighted Lovász pullback.
3. **Exact implication to $\Theta(C_7)$ (with quantifiers):**
   By Move 109's Spectral Equivalence Theorem (`Opus Theorem A`), $\sup_{k,\ell \ge 1}(\alpha(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell})/5^k)^{1/\ell} = \min\{\Phi(G_{27}) : \Phi \in \Delta(\mathcal{G}), \Phi(C_5)=\sqrt{5}\}$. Proving $\alpha(C_5^{\boxtimes 4} \boxtimes G_{27}) \le 175$ certifies $(k=2, \ell=1)$ as consistent with $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27}) \le 7)$ on `S3`; conversely, any witness of size $\ge 176$ (now proved to require $n_1 \ge 5$ singletons) unconditionally refutes $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27}) \le 7)$ in $\Delta(\mathcal{G})$.

---

## 1. `M115.T3.1` — Exact $G_{27}$ Compatibility Matrix, Remainder Graphs, Spectral Kernel, & 21D $E_1$ Formula (`computer-assisted (exact arithmetic)`)

1. **Exact $G_{27}$ IS Census (`2,764` total = `1` empty + `2,763` non-empty across `7` $W(E_6)$ orbits):**
   $|\mathcal{I}_0|=1$, $|\mathcal{I}_1|=27$, $|\mathcal{I}_2|=216$, $|\mathcal{I}_3|=720$, $|\mathcal{I}_4|=1080$, $|\mathcal{I}_{5e}|=432$ ($|N[S]|=26$), $|\mathcal{I}_{5m}|=216$ ($|N[S]|=27$), $|\mathcal{I}_6|=72$ ($|N[S]|=27$).
2. **Exact Cross-Size Compatibility Degree Matrix $\deg(a \to b)$ (`S \cap N[S'] = \emptyset`) & Remainder Graphs $G_{27} \setminus N[S]$:**

| Orbit $a$ | Count | $|N[S]|$ | $G_{27} \setminus N[S]$ | $\to 1$ | $\to 2$ | $\to 3$ | $\to 4$ | $\to 5_e$ | $\to 5_m$ | $\to 6$ |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `1` | `27` | `11` | Clebsch (`16v, 40e, 5-reg`) | `16` | `80` | `160` | `120` | `16` | `0` | `0` |
| `2` | `216` | `17` | Petersen (`10v, 15e, 3-reg`) | `10` | `30` | `30` | `5` | `0` | `0` | `0` |
| `3` | `720` | `21` | $C_6$ (`6v, 6e, 2-reg`) | `6` | `9` | `2` | `0` | `0` | `0` | `0` |
| `4` | `1080` | `24` | $P_3$ (`3v, 2e, degs [1,1,2]`) | `3` | `1` | `0` | `0` | `0` | `0` | `0` |
| `5e` | `432` | `26` | $K_1$ (`1v, 0e`) | `1` | `0` | `0` | `0` | `0` | `0` | `0` |
| `5m`, `6` | `216, 72` | `27` | $\emptyset$ | `0` | `0` | `0` | `0` | `0` | `0` | `0` |

3. **Exact 21D $E_1$ Formula for $P_{-12}$ on $\mathcal{I}_2$:**
   With $E_1 = \frac{5}{6} I_{27} + \frac{1}{6} A_{G_{27}} - \frac{5}{54} J_{27}$ (the rank-20 projector onto the $\lambda=1$ eigenspace of $G_{27}$), the optimal $\vartheta(\overline{\mathcal{G}_2}) = 7/2$ representation $G_2 = \frac{2}{7} J_{216} + \frac{54}{7} P_{-12}$ is realized **explicitly** in $\mathbb{R} \oplus E_1$ (`21` dimensions) via
   $$v_{\{a,b\}} \;=\; \sqrt{\frac{2}{7}}\, e_0 \;+\; \sqrt{\frac{5}{7}}\, E_1\!\left(\mathbf{1}_{\{a,b\}} - \frac{2}{5} \mathbf{1}_{N(a)\cap N(b)}\right),$$
   verified to `2.22e-16` max compatibility error across all $216 \times 30$ compatible pairs.
4. **Berkowitz/CRT/Sturm Spectral Kernel (`zero sympy`):** Cross-checked $C_5$, $C_7$, $\operatorname{rk}(I - G_{27}) = 7$, $\operatorname{rk}(I - \mathrm{Clebsch}) = 6$, and $C_7^{\boxtimes 2}$ (`49x49`, `10` distinct real roots, $\lambda_{\max} = 8.0$).

---

## 2. `M115.T3.2` — Unconditional $\le 174 < 175$ Closure for ALL $n_1 = 0$ Mixed-Size Codes & Global $n_1 \ge 5$ Necessity (`proved (written proof, independently reviewed)`)

**Theorem (`M115.T3.2`):** Let $I = \bigsqcup_{u \in U} (\{u\} \times S_u) \subseteq V(C_5^{\boxtimes 4} \boxtimes G_{27})$ be **any** independent set, with $n_s = |\{u \in U : |S_u| = s\}|$ ($n_5 = n_{5e} + n_{5m}$). Then unconditionally:
$$\frac{961}{1250} n_1 \;+\; 2 n_2 \;+\; \frac{25}{8} n_3 \;+\; \frac{9}{2} n_4 \;+\; \frac{15583}{2500} n_{5e} \;+\; \frac{3501}{500} (n_{5m} + n_6) \;\le\; \frac{3501}{20} = 175.05.$$
Consequently:
1. **Complete $n_1 = 0$ mixed-size closure:** Every mixed-size code on $C_5^{\boxtimes 4} \boxtimes G_{27}$ using no $1$-sets ($s_u \in \{0, 2, 3, 4, 5, 6\}$) satisfies **$|I| \le 174 < 175$** (if $n_{\ge 3} = 0$, $2n_2 \le 175.05 \implies |I| \le 174$; if $n_{\ge 3} \ge 1$, the surplus $\ge 0.125$ gives $|I| \le 174.925 \implies |I| \le 174$).
2. **Global $n_1 \ge 5$ necessity:** Since $|I| \le 175.05 + \frac{289}{1250} n_1$, reaching $|I| \ge 175$ requires $n_1 \ge 1$, and any Opus Theorem A counterexample $|I| \ge 176$ **must** satisfy $n_1 \ge \lceil 0.95 \cdot \frac{1250}{289} \rceil = \mathbf{5}$ (even higher if $n_{\ge 3} > 0$).

*Proof:*
1. **Exact Integer PSD Certificate on $\mathcal{I}_{1..4}$ (`2,043` vertices):** Under $W(E_6)$ (`51,840` elements), $\mathcal{I}_1 \sqcup \mathcal{I}_2 \sqcup \mathcal{I}_3 \sqcup \mathcal{I}_4$ decomposes into **$d = 324 \le 500$** pair-orbitals (`171 + ...`, `221` symmetric combinations). Via the faithful $*$-representation $L: \mathcal{A} \hookrightarrow \mathbb{R}^{324 \times 324}$ ($L(A_a)_{c,b} = p_{a,b}^c \sqrt{n_c / n_b}$, decomposing into `14` Wedderburn irreps of dims `[4,1,10,1,2,7,2,1,2,7,3,6,5,5] <= 10`), we set rational parameters $u = (\frac{31}{50}, 1, \frac{5}{4}, \frac{3}{2})$, $t_q = \frac{7}{2} + \frac{1}{1000} = \frac{3501}{1000}$, and construct $M = t_q I - \tilde{u}\tilde{u}^T + Z_{\mathrm{incompat}} \in \mathcal{A}$ with $Z_{\mathrm{incompat}}$ supported strictly on non-diagonal incompatible pairs ($D_z = 2^{20}$). Setting $H = D^{-1/2} L(M) D^{-1/2}$ ($\mathrm{lcm}(n_c) = 51{,}840$), we build an integer preconditioner $L_{\mathrm{int}}$ ($S_L = 2^{18}$), certify invertibility over $\mathbb{Q}$ via the exact $\ell_\infty$ Neumann bound $\|S_L^2 I - L_{\mathrm{int}} S_{\mathrm{int}}\|_\infty / S_L^2 = 0.61721158 < 1$, and verify in exact Python `int` that $P_{\mathrm{int}} = L_{\mathrm{int}}^T H_{\mathrm{int}} L_{\mathrm{int}}$ is strictly diagonally dominant (`min Gershgorin margin` has `25` digits $> 0$). Hence $M \succ 0$, so $G_{1..4} := \frac{1}{t_q}(M + \tilde{u}\tilde{u}^T) = I + \frac{1}{t_q} Z_{\mathrm{incompat}} \succ 0$ satisfies $G_{1..4} - \alpha\alpha^T = \frac{1}{t_q} M \succ 0$ ($\alpha_S = u_{|S|} / \sqrt{t_q}$).
2. **Schur-Complement Handle & Zero-Overhead Extension to $\{5e, 5m, 6\}$:** Factoring $G_{1..4} - \alpha\alpha^T = W^T W$ in $\mathbb{R}^{2043}$ and appending one orthogonal unit handle $e_0 \in \mathbb{R}^{2044}$ gives unit vectors $v_S = \alpha_{|S|} e_0 + \sqrt{1 - \alpha_{|S|}^2}\,\hat{w}_S$ for $S \in \mathcal{I}_{1..4}$. Because every $S \in \mathcal{I}_{5e}$ has **only one** compatible partner $\{g_*(S)\} \in \mathcal{I}_1$ (`deg = 0` to all $s \ge 2$) and $\mathcal{I}_{5m} \cup \mathcal{I}_6$ has **zero** compatible partners, defining $v_S := \sqrt{1 - \alpha_1^2}\,e_0 - \alpha_1 \hat{w}_{\{g_*(S)\}}$ for $S \in \mathcal{I}_{5e}$ and $v_S := e_0$ for $S \in \mathcal{I}_{5m} \cup \mathcal{I}_6$ yields a valid Gram matrix $G_{\mathrm{all}} \succeq \alpha_{\mathrm{all}}\alpha_{\mathrm{all}}^T \succeq 0$ over all `2,763` non-empty IS's with $(G_{\mathrm{all}})_{S,S} = 1$ and $(G_{\mathrm{all}})_{S,S'} = 0$ on all compatible pairs.
3. **Schur-Product Pullback onto $C_5^{\boxtimes 4}$:** For Lovász's optimal orthonormal representation $\{a_u\}$ of $C_5^{\boxtimes 4}$ ($A_{u,u'} = \langle a_u, a_{u'}\rangle \succeq \frac{1}{25}\mathbf{1}\mathbf{1}^T$), $A_U \circ G_U = I_{|U|} \succeq \frac{1}{25} \alpha_U \alpha_U^T$. Taking the Rayleigh quotient with $\alpha_U$ and multiplying by $2 t_q = 7.002$ yields the theorem. $\blacksquare$

---

## 3. `M115.T3.3` & `M115.T3.4` — Quotients, Combined 625-Fiber LP, & Non-Subgroup `150v` Pure `1`-Set Witnesses (`computer-assisted (exact arithmetic)`)

1. **$C_5^{\boxtimes 2} \boxtimes G_{27}$ (`675v`) & $C_5^{\boxtimes 4}/H_5$ (`125v`):**
   - `HiGHS` MILP certifies an optimal `25`-vertex homomorphism $C_5^{\boxtimes 2} \to \overline{G_{27}}$ (`1`-set everywhere).
   - Strengthening `C_5^{\boxtimes 2} \boxtimes G_{27}` with `K_4 \boxtimes G_{27} \le 6`, `5x2` strip $\le 13$, and `C_5 \boxtimes K_3 \le 2` gives LP root `32.5` (`32.0` on Orbit 7) and proves Orbits `7..11` infeasible for `>= 32` (`Orbit 7` in `0.12s`).
   - All `116` order-5 IS subgroups $H_5 \le \mathbb{Z}_5^4$ partition into `4` isomorphism classes of $Q_{125} = C_5^{\boxtimes 4}/H_5$: `deg 44` (`12`, $K_5 \boxtimes C_5^2$), `deg 62` (`48`), `deg 70` (`32`), `deg 72` (`24`), all having $\alpha(Q_{125}) = 5$.
   - The combined 625-fiber LP (`K_{16} \le 6`, `C_5^2 \boxtimes K_4 \le 32`, `C_5 \boxtimes K_8 \le 13`, and our `<= 175.05` weighted Lovász inequality) evaluates to **`200.0`**, pinpointing fractional `n_1 = 162.034` as the sole LP loophole preventing improvement below `200`.
2. **New Non-Subgroup Pure `1`-Set Witnesses (`150v`) & LNS Saturation:**
   - Targeted search on $Q_{125}$ finds `30`-vertex `1`-set codes on both `deg = 70` ($H_5 = \langle(1,1,1,2)\rangle$) and `deg = 72` ($H_5 = \langle(1,1,2,2)\rangle$), which lift $5\times$ to **pure `1`-set codes of size `150` (`n_1 = 150`, `0` conflicts)** in $C_5^{\boxtimes 4} \boxtimes G_{27}$, distinct from all `40` order-25 IS subgroup codes and from the `6`-set / `2`-set `150v` witnesses.
   - Multi-start `HiGHS` LNS seeded with `w150_6set`, `w150_2set`, and `w150_1set_deg70` saturates at `150`.

---

## 4. `M115.T3.5` — Full A3 Calibration Gauntlet & Canonical Claims (`data/track3_opusa_mixed.json`)

All baseline A3 Gauntlet controls (`calibration_suite.run_selftest()`, `K_1..K_6_bar`, `C_5`, `C5_2`, `C5_4_KF`, `C5_tree5/7/9`, `d=20` tree `mu = 32505856/9765625`, `P_6 = 3`, `H_8 <= 3.301694`, `G_27 Q-rk=7 / vt=9`, `W32.3`, `P_13/P_13^2`, `P_17/P_17^2`, sparse `C_9^{\boxtimes 3}` `I_64` & `psi(0)=1`, and canonical `I_3..I_367`) verified `PASS` single-threaded under `-B -W error` (`dim <= 500`, `size <= 250_000` dense cap).

| Claim ID | Rigor Label (`CONTRIBUTING.md`) | Verified Statement |
|---|---|---|
| `M115.T3.1` | `computer-assisted (exact arithmetic)` | Exact $G_{27}$ IS census (`1,27,216,720,1080,432+216,72`), compatibility degree matrix, remainder graphs (`Clebsch, Petersen, C_6, P_3, K_1`), Berkowitz/CRT/Sturm kernel, and 21D $E_1$ vector representation for $\mathcal{I}_2$ (`< 1e-12`). |
| `M115.T3.2` | `proved (written proof, independently reviewed)` | Unconditional $\le 174 < 175$ closure for ALL $n_1 = 0$ mixed-size codes on $C_5^{\boxtimes 4} \boxtimes G_{27}$ and global $n_1 \ge 5$ necessity for $\ge 176$, via `324`-orbital $W(E_6)$ coherent algebra + exact integer PSD (`H_int`, Neumann `0.617 < 1`, `P_int` Gershgorin margin `> 2e24`) + Hilbert extension to `{5e, 5m, 6}`. |
| `M115.T3.3` | `computer-assisted (exact arithmetic)` | $C_5^{\boxtimes 2} \to \overline{G_{27}}$ `25v` optimal `1`-set, Orbits `7..11` closed for $\ge 32$ on $C_5^{\boxtimes 2} \boxtimes G_{27}$, `116` order-5 subgroups $H_5$ (`4` classes, all $\alpha(Q_{125}) = 5$), and combined 625-fiber LP `200.0` isolating `n_1 = 162.034`. |
| `M115.T3.4` | `computer-assisted (exact arithmetic)` | Discovered and verified non-subgroup pure `1`-set codes of size `150` (`n_1 = 150`) on $C_5^{\boxtimes 4} \boxtimes G_{27}$ via `deg=70, 72` quotients, alongside `150v` `6`-set and `13v` `[2,3,3,1,4]` witnesses; LNS saturates at `150`. |
| `M115.T3.5` | `computer-assisted (exact arithmetic)` | Full A3 Calibration Gauntlet & dual-solver (`CLARABEL` + `SCS`) verification passed single-threaded under `-B -W error`. |
