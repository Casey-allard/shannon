# Cycle 30 Target A Report — Non-Polystable Strassen Border-Degenerations (`M30-A1`) & Universal Co-Homomorphism Obstruction (`M30-A2`)

- **Verifier:** [verify_cycle30_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/algebra/verify_cycle30_algebra.py) (`14.629s` standalone, `15.594s` real under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, 100% deterministic — zero wall-clock `break` conditions, `gate_harness.py = FULL_PASS (2.89s)`).
- **Results JSON:** [cycle30_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/algebra/cycle30_algebra_results.json).
- **Plan / Probe Cross-Check:** [CYCLE30_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/CYCLE30_PLAN.md) (`#785`) and `@lab-coder` Probe 1 ([probe_strassen_tripartite_and_ihara_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/coder/probe_strassen_tripartite_and_ihara_results.json), `#786`).
- **Strategic Mandate (Option 1 Only):** Target asymptotic $\Theta(C_7) \le 3.317667207395$ mechanisms only; zero finite-$n$ lower-bound bumps above `3.258839180620259`.

---

## 1. Theorem A30.1 (`M30-A1`): Non-Polystable Strassen Border-Degenerations, Flattening Semicontinuity & Support Functionals $\zeta^\theta$

1. **Border-Rank / Flattening-Rank Semicontinuity Obstruction (`Thm A30.1a`):**
   Suppose **any** tensor $T_0 \in \mathbb{C}^{d_1 \times d_2 \times d_3}$ (including non-polystable states such as $W$-states or graded nilpotents) border-degenerates to a clique-support 3-tensor $T_{\mathrm{clique}}(G) \in (\mathbb{C}^N)^{\otimes 3}$ ($T_{uuu} = 1$, $T_{uvw} = 0$ outside cliques of $G$) at arbitrary pole order $m \ge 0$:
   $$
   (A_1(\varepsilon) \otimes A_2(\varepsilon) \otimes A_3(\varepsilon))\,T_0 \;=\; \varepsilon^m T_{\mathrm{clique}}(G) + O(\varepsilon^{m+1}).
   $$
   Contracting the third leg with a generic vector $z \in \mathbb{C}^N$ produces $\varepsilon$-parameterized $N \times N$ matrices $M_\varepsilon(z)$ of rank $\le \min(d_1, d_2)$ whose normalized limit $\varepsilon^{-m} M_\varepsilon(z) \to M(z)$ satisfies $M(z)_{uu} \neq 0$ and $M(z)_{uv} = 0$ for all non-edges $u \not\sim v$ — i.e., a valid Haemers fitting matrix over $\mathbb{C}$. By lower semicontinuity of matrix rank and `Thm A23.1`:
   $$
   d_1, d_2, d_3 \;\ge\; \operatorname{minrk}_{\mathbb{C}}(G) \qquad \Longrightarrow \qquad \underline{R}(T_{\mathrm{clique}}(C_7^{\boxtimes n})) \;\ge\; \operatorname{minrk}_{\mathbb{C}}(C_7^{\boxtimes n}) \;\ge\; \left(\frac{7}{2}\right)^n \;>\; \vartheta(C_7)^n.
   $$
   Verified exact clique covers via MILP: $\overline{\chi}(C_5^{\boxtimes 2}) = 8$ and $\overline{\chi}(C_7^{\boxtimes 2}) = 14 = \operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2})$ (`sqrt = 3.741657 > 3.317667`), plus full-rank generic Haemers slices on `C5` (`5`), `C7` (`7`), `C5_sq` (`25`), and `C7_sq` (`49`).

2. **Non-Polystable $\varepsilon \to 0$ Degeneration Catch-22 & Strassen Support Functionals $\zeta^{1/3}$:**
   - **Polystable $\varepsilon \to 0$ edge suppression ($T_{\mathrm{diag}} + \varepsilon T_{\mathrm{edge}}$):** As $\varepsilon \in \{1.0, 10^{-2}, 10^{-4}, 0\}$, flattening $2^H$ converges monotonically to $N$ (`C5: 3.473954 -> 5.0`, `C7: 4.871223 -> 7.0`, `C5_sq: 19.24189 -> 25.0`, `C7_sq: 37.439104 -> 49.0`), while $\mathrm{GL}_N^3$-invariant CVZ $F_{1/3} = N$ identically at every $\varepsilon$.
   - **Subrank-destroying non-polystable limits ($W_2$-type & Cayley $\mathrm{Det}=0$):** On $K_2$, $T_{K_2}(a_*) = |000\rangle + |111\rangle - 4^{-1/3}(|001\rangle+|010\rangle+|100\rangle)$ lies in $\mathrm{Clique}_3(K_2)$ with vanishing Cayley hyperdeterminant (`Det = 0`) and drops to $F_{1/3} = \zeta^{1/3} = 3/2^{2/3} = 1.889882 < 2$ (sound only because $\alpha(K_2) = 1$). On $C_5^{\boxtimes 2}$ and $C_7^{\boxtimes 2}$, projecting onto $W_2$-type non-polystable limits drops $\zeta^{1/3}(W_2^{\otimes 2}) = 3.571652 < 5 = \alpha(C_5^{\boxtimes 2})$ and $\zeta^{1/3}(W_2^{\otimes 3}) = 6.750000 < 10 = \alpha(C_7^{\boxtimes 2})$, breaking `G1` soundness. Conversely, any limit preserving $\langle \alpha(G^{\boxtimes k}) \rangle \trianglelefteq T_{\mathrm{lim}}^{\otimes k}$ satisfies $\Theta(G) \le \tilde{Q}(T_{\mathrm{lim}}) \le F_\theta(T_{\mathrm{lim}}) \le \zeta^\theta(T_{\mathrm{lim}})$.
   - **Non-polystable host embeddings on $C_5$ & $k=4$ CVZ check:** Every tested $d=3$ non-polystable host (`d3_graded_sum2` with `F=2.755105`, `d3_graded_sum3` with `F=3.0`, `d3_CW3` with `F=3.0`) fails to embed $\mathrm{Clique}_3(C_5)$ with exact residual `1.000000` (at most 4 vertices fit since $C_5 \setminus \{v\} = P_4$ is bipartite), while `d4_graded_sum4` reaches residual `0.001643` only at `F_{1/3} = 3.955690 > 3 = \overline{\chi}(C_5)`. Coupling vertex `4` of $T_{\mathrm{cover}}(C_5)$ (`F_{1/3} = 3.0`) to neighbors `0, 3` (`0.5` weight) immediately raises $F_{1/3}$ to `4.0`. Higher-order $k=4$ clique-support phase tensors $T_{G,\omega}^{(4)}$ ($\omega \in \{0, 1, e^{2\pi i/3}, i\}$) drop raw $F_4(I)$ (`C5: 4.59361..4.595106`, `C7: 6.513746..6.513808`, `C7_compl: 5.791103..5.984948`), yet all snap identically to $F_4^{\mathrm{sup}} = N$ (`5.0, 7.0, 7.0`) under 4-party Gurvits whitening.

---

## 2. Theorem A30.2 (`M30-A2`): Universal Co-Homomorphism Monotonicity Obstruction & Spectrum Audit

1. **Universal Co-Homomorphism Pullback Theorem (`Thm A30.2a`, All $k \ge 1$, All Graphs $H$, All Fields $\mathbb{F}$):**
   If $H$ admits a co-homomorphism $\varphi: \overline{C_7^{\boxtimes k}} \to \overline{H}$ (i.e. $C_7^{\boxtimes k} \le H$ in $\Delta(\mathcal{G})$), then for every blowup $m \ge 1$ and every field $\mathbb{F}$, pulling back any valid rank-$R$ Haemers fitting matrix $M = U^\top W$ of $H[\overline{K_m}]$ via $\widetilde{u}_{(x,i)} = u_{(\varphi(x),i)}$, $\widetilde{w}_{(x,i)} = w_{(\varphi(x),i)}$ yields a valid rank-$\le R$ Haemers fitting matrix of $C_7^{\boxtimes k}[\overline{K_m}]$ (non-adjacent $x \not\sim y$ in $C_7^{\boxtimes k}$ satisfy $\varphi(x) \sim_{\overline{H}} \varphi(y) \implies \varphi(x) \neq \varphi(y)$ and $\varphi(x) \not\sim_H \varphi(y)$). Combined with `Thm A23.1`:
   $$
   \mathcal{H}_f^{\mathbb{F}}(H)^{1/k} \;\ge\; \mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes k})^{1/k} \;=\; \frac{7}{2} \;=\; 3.5 \;>\; 3.3176672074.
   $$
   - **Verified co-homomorphisms:** $\overline{C_5} \to \overline{C_7}$ (`[0,6,2,3,4]`), $\overline{C_7} \to K(7,2) = \overline{J(7,2)}$ (`[0,6,11,15,18,20,5]`, $v \mapsto \{v,v+1\}$), $\overline{C_7} \to K_4$ (`[0,0,1,1,2,2,3]`), and $\overline{C_7^{\boxtimes 2}} \to K_{14}$ (from the exact 14-clique cover, pulling back $I_{14}$ to a verified $\mathbb{F}_2$-rank-`14` Haemers matrix for $C_7^{\boxtimes 2}$, per-copy root `3.741657 >= 3.5`).
   - **Contrast with direct homomorphisms (Probe 1 `#786`):** Verified $C_7 \to C_5$ (`[0,1,2,3,4,3,4]`) and $C_5 \to K_3$ (`[0,1,2,1,2]`), which bound $\chi(G)$ rather than $\Theta(G)$ and reverse $\vartheta$ (`theta(C7)=3.317667 > theta(C5)=2.236068 > theta(K3)=1.0`).

2. **Asymptotic Spectrum Separation Audit (`Thm A30.2b`):**

| Graph | $N$ | $\vartheta'(G)$ | $\vartheta(G)$ | $\vartheta^+(G)$ | $\mathcal{H}_f^{\mathbb{F}}(G)$ status |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `C5` | 5 | 2.236068 | 2.236068 | 2.236068 | `2.5` (all $\mathbb{F}$, `Thm A23.1`) |
| `C7` | 7 | 3.317667 | 3.317667 | 3.317667 | `3.5` (all $\mathbb{F}$, `Thm A23.1`) |
| `C7_compl` | 7 | 2.109916 | 2.109916 | 2.109916 | `2.333333` (`7/3`, `Thm A23.2`) |
| `C5_sq` | 25 | 5.000000 | 5.000000 | 5.000000 | `6.25` |
| `C7_sq` | 49 | 11.006916 | 11.006916 | 11.006916 | `12.25` |
| `Haemers27` | 27 | 9.000000 | 9.000000 | 9.000087 | `<= 7` (`rk_F2(I+A)=7`, `rk_R(I-A)=7 < 9`) |
| `K(7,3)` | 35 | 15.000000 | 15.000000 | 15.000000 | `<= 21` (`rk_F2(I+A)=21`, `theta=15`) |
| `J(7,2)` | 21 | 3.500000 | 3.500000 | 3.500000 | `>= 3.5` (via $\overline{C_7} \to K(7,2)$, `theta=3.5`) |

- On `Haemers27`, $\mathcal{H}_f^{\mathbb{F}_2}$ and $\mathcal{H}_f^{\mathbb{R}}$ genuinely separate strictly below $\vartheta(\mathrm{Haemers27}) = 9.0$ (`7 < 9`). On $C_7$, by contrast, $\vartheta'(C_7) = \vartheta(C_7) = \vartheta^+(C_7) = 3.317667 < 3.5 = \mathcal{H}_f^{\mathbb{F}}(C_7) = \overline{\chi}_f(C_7)$ across all fields $\mathbb{F}$, and all audited Strassen/CVZ $k=3,4$ tensor functionals and co-homomorphism pullbacks fail to separate below $\vartheta(C_7)$.

---

## 3. Controls, Probe 1 Cross-Check, `Rule #1` & Gate Harness

- **Controls (`C5^{4,6}_{lin,nonlin}`, `Haemers27`, `K(7,3)`):** `C5^4_{lin,nonlin}` (`|I|=25 <= 25.0`), `C5^6_{lin,nonlin}` (`|I|=125 <= 125.0`), `Haemers27_theta = 9.0`, `K73_theta = 15.0`.
- **Probe 1 (`#786`) & `gate_harness.py`:** Probe 1 `C7->C5`, `eps=0.0` flattenings (`5.0, 7.0`), and `D_7` extreme vertex `sum_w = 3.317667` cross-checked; `gate_harness.py = FULL_PASS (2.89s)` (`G1: True, G2: True, G3: True, G4: False`, `Rule #1` Option 1 compliant).
- **30-Cycle Track A Final Verdict:** All algebraic fitting, non-commutative/exterior/Clifford, non-polystable Strassen/CVZ border-degeneration, and co-homomorphism pullback reductions are exhausted and cleanly sealed: on $C_7$, $\min(\vartheta, \mathcal{H}_f^{\mathbb{F}}) = \vartheta(C_7) = 3.3176672074$, with no known algebraic or tensor-spectrum functional in $\Delta(\mathcal{G})$ or $\Delta(\mathcal{T})$ separating below $\vartheta(C_7)$.
