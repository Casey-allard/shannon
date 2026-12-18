# Cycle 26 — Target B Report (`@inventor-banach`, Option-1 Sprint 1)

- **Deliverables:** [verify_cycle26_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/banach/verify_cycle26_banach.py), [cycle26_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/banach/cycle26_banach_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`34.01s`** (`34.009s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `gate_harness.py = FULL_PASS (2.279s)`.
- **Probe 1 Cross-Check:** Verified `F262, F294, F299, F325` digest + `gen24` baselines (`theta(U_1)^(1/7) = 3.253636`, `H_{15,4}^{priv_glue}` `2,793,726` zero cosets) against [probe_gen24_privglue_and_openai_corpus_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/coder/probe_gen24_privglue_and_openai_corpus_results.json).

---

## 1. `M26-B1` (`Thm B26.1`): Can OpenAI `F325`, `F262`, or `F294/F299` Evade `gen24` `Thm W32.4(a)`?

`gen24` `Thm W32.4(a)` proves that every $\otimes$-closed bipartite cone relaxation $\mathcal{C}_{n^2}$ containing $\mathrm{PSD}$ bipartite couplings collapses via $V_n^* X V_n \in \mathcal{COP}_n \implies \ge \vartheta(G)$. Auditing the three non-commutative / operator-algebraic tools from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`:

1. **`Thm B26.1a` (`F325` — Complete Crouzeix & Non-Hermitian Numerical Range Collapse):**
   - For ANY non-Hermitian matrix $B \in M_N(\mathbb{C})$ with $\operatorname{Re}(B_{uu}) \ge 1$ and $\operatorname{Re}(B_{uv}) \ge 1$ on $\overline{E}(G)$, its Hermitian part $H(B) = \frac{1}{2}(B + B^*)$ lies in $\mathcal{L}_\theta(G)$, forcing
     $$w(B) \ge \max \operatorname{Re} W(B) = \lambda_{\max}(H(B)) \ge \vartheta(G).$$
     Verified across `C5` (`2.236068 <= 2.839639 <= 2.839862`), `C7` (`3.317667 <= 4.568629 <= 4.588332`), `C7_compl` (`2.109916 <= 3.166330 <= 3.167116`), and `Haemers27` (`9.0 <= 14.171347 <= 14.171359`).
   - Non-normal `C_7` matrix $B_{7,\mathrm{nn}}$ (`||[B,B*]||_F = 3.496625`) satisfies `F325`'s complete Crouzeix inequality $\|P[B_{7,\mathrm{nn}}]\| / \sup_{z \in W(B)} \|P(z)\| = 0.999188 \le 2.0$.
   - Numerical radius $w$ fails `G3` on nilpotent $J_2$ (`w(J_2) = 0.5`, `w(J_2 x J_2) = 0.5 > 0.25`). Replacing $w(B)$ with Kronecker-multiplicative spectral radius $\rho(B)$ (`G3` holds) **breaks `G4` ($\alpha \le f$):** on $P_3$ ($\alpha = 2$), the explicit matrix $B_{P_3} = \begin{pmatrix} 1 & 1 & 1 \\ 1 & 1 & i \\ -1/2 & i/2 & 1 \end{pmatrix}$ satisfies $(B_{P_3}-I)^3 = 0$ (`nilp_err = 0.0`) so $\rho(B_{P_3}) = 1.000006 < \alpha(P_3) = 2$ (while $w(B_{P_3}) = 2.060660 \ge 2$).

2. **`Thm B26.1b` (`F262` — Sharp 1D Matrix Lieb–Thirring & Channel Commutativity):**
   - `F262` proves $L_{\gamma, 1}^{\mathrm{mat}} = L_{\gamma, 1}^{\mathrm{sc}}$ ($L_{1,1}^{\mathrm{sc}} = 4/(3\sqrt{3}\pi) = 0.245035$; discrete $M=80$ FD 1-soliton calibration gives `0.245444`) with equality iff $W(x)$ is a direct sum in a **constant unitary basis** of scalar $\operatorname{sech}^2$ solitons.
   - Using Lovász's optimal orthogonal representation $\{u_v\}$ of $C_5$ and $C_7$, commuting orthogonal edge pairs saturate $R_{\mathrm{LT}}$ (`1.001522` on $C_5$, `1.001500` on $C_7$), whereas shifted non-commuting pairs drop strictly below $1$ (`0.958479` on $C_5$, `0.986952` on $C_7$; uniform all-vertex: `0.965970` / `0.967140`).
   - **Obstruction (`G3`/`G4`):** On every independent set $S$, Lovász complement vectors commute/decouple into $|S|$ independent scalar solitons attaining the sharp constant, while 1D Schrödinger eigenvalue sums add rather than multiply under Kronecker sum $H_1 \otimes I + I \otimes H_2$ (`G3` break).

3. **`Thm B26.1c` (`F294/F299` — Haagerup Collapse of Finite-Dim Quasitraces):**
   - By Haagerup (2014, *Ann. Math.*), every $2$-quasitrace on an exact $C^*$-algebra — in particular on finite-dimensional $M_n(\mathbb{C})$ — is automatically linear (a trace), collapsing finite-dimensional quasitrace cones to $\mathrm{PSD}_n$ and **`Thm W32.4(a)`** ($\ge \vartheta(G)$). Non-additive $2$-quasitraces (`F294`, $A \otimes_{\min} C_r^*(\mathbb{F}_2)$) and characterless central-sequence $\mathcal{Z}$-stable tensor powers (`F299`) live strictly in non-exact / infinite-dimensional $C^*$-algebras.
   - Any finite-dim Schatten-$p$ surrogate ($p \in (0, \infty]$) on optimal $B^* \in \mathcal{L}_\theta(G)$ satisfies $\|B^*\|_{S_p} \ge \|B^*\|_{\mathrm{op}} \ge \vartheta(G)$, verified on `C5` (`S_op=2.236068, S_2=4.056967, S_0.5=40.124612`), `C7` (`3.317667, 6.701183, 106.197001`), `C7_compl` (`2.109916, 5.344015, 98.549316`), and `Haemers27` (`9.0, 25.135632, 2287.978258`).

---

## 2. `M26-B2` (`Thm B26.2`): Multi-Copy `NPA-(1+AB)` Submultiplicativity Audit & `G[Kbar_2]` Blowup Scaling

1. **Strong-Product `G2/G3` Supermultiplicative Break (`C5 x C7` and `C7 x C7_compl`):**
   - Using exact $(\mathrm{Aut}_0(G) \times S_k)$ DC block-diagonalized `NPA-(1+AB)` (and CP-SAT exact $\alpha = 7$ on both products):
     - **`C5 x C7`** ($\alpha = 7, \vartheta = 7.418529$, `block_dims=[8,6,7,5]`): `k=6: -2.81e-12`, `k=7: +1.26e-10` (feasible), `k=8: +3.183470e-4` (`dual_min_eig = -2.94e-17`, infeasible) $\implies \alpha_q^{(1+AB)}(C_5 \boxtimes C_7) = 7 > \alpha_q(C_5)\alpha_q(C_7) = 2 \cdot 3 = 6$!
     - **`C7 x C7_compl`** ($\alpha = 7, \vartheta = 7.000000$, `block_dims=[10,9,8,7]`): `k=6: -1.33e-9`, `k=7: +6.68e-12` (feasible), `k=8: +2.108331e-4` (`dual_min_eig = -4.21e-17`, infeasible) $\implies \alpha_q^{(1+AB)}(C_7 \boxtimes \overline{C_7}) = 7 > \alpha_q(C_7)\alpha_q(\overline{C_7}) = 3 \cdot 2 = 6$!
   - **Conclusion:** Like `Las_2^+` (`Thm W30.1`), `NPA-(1+AB)`'s finite-$n$ quantum independence number $\alpha_q^{(1+AB)}$ **violates `G3` supermultiplicatively** and therefore cannot certify $\Theta(C_7) < 3.317667$ (`Rule #1`).

2. **Exact Wreath-Reduced Blowup Scaling `G[Kbar_2]` ($S_2^{N_b-1} \rtimes \mathrm{Aut}_0(G) \times S_k$):**
   - **`C7[Kbar_2]`** ($N=14, \alpha=6, 2\vartheta=6.635334$, `block_dims=[3,2,1,1]`): cross-checked vs `D_7`-only solver (`max_diff = 1.023e-9`); `k=6: +4.01e-12`, `k=7: +2.666658e-3` $\implies \alpha_q^{(1+AB)}(C_7[\overline{K_2}]) = 6$.
   - **`C5_sq[Kbar_2]`** ($N=50, \alpha=10 = 2\vartheta$, `block_dims=[4,2,2,1,4,1,1,1]`): `k=10: -9.88e-12`, `k=11: +1.735252e-4` $\implies \alpha_q = 10$.
   - **`C7_sq[Kbar_2]`** ($N=98, \alpha=20, 2\vartheta=22.013831$, `n_y2=8, n_t3=42`, `block_dims=[8,5,5,3,10,1^7]`): `k=20: -2.393708e-6` (`2.955s`, feasible), `k=21: +1.541587e-6` (`0.965s`, within `eps=1e-5`), **`k=22: +1.627679e-5 > eps=1e-5`** (`dual_min_eig = -2.15e-17`, `9.815s`) $\implies \alpha_q^{(1+AB)}(C_7^{\boxtimes 2}[\overline{K_2}]) \le 21 < 2\vartheta(C_7^{\boxtimes 2}) = 22.013831$.

---

## 3. Controls, Gates (`G1–G4`), `gate_harness.py`, `Alon (1998)` & `Rule #1`

- **Charter Controls:** `Haemers27` (`alpha=6, vartheta=9`), `K(7,3)` (`N=35, alpha=15, theta=15.0, chi_bar=18`), `C5^4_lin25 = 25`, `C5^4_nonlin25 = 25`, `C5^6_lin125 = 125`, `C5^6_nonlin125 = 125`.
- **Gate Harness (`gate_harness.py`):** Anchor Lovász `FULL_PASS` (`2.279s`; `G1=True, G2=True, G3=True, G4=False`).

| Candidate | `G1` ($C_5=\sqrt{5}$) | `G2` (Compl Lock) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) | Obstruction (`Rule #1` / `Thm W32.4(a)`) |
|---|---|---|---|---|---|
| `F325` $w(B)$ | True | True | False (`J_2`) | False | $w(B) \ge \lambda_{\max}(H(B)) \ge \vartheta(G)$ |
| `F325` $\rho(B)$ | None | False | True | False | Breaks $\alpha \le f$ on $P_3$ ($\rho=1 < 2$) |
| `F262` Lieb–Thirring | None | None | False | False | Additive on Kronecker sums; commuting IS saturates |
| `F294/F299` Quasitrace | True | True | True | False | Haagerup (2014) collapses $M_n(\mathbb{C})$ to `Thm W32.4(a)` |
| `NPA-(1+AB)` $\alpha_q$ | True | False | False | True (finite-$n$) | Supermultiplicative break (`C5xC7: 7>6`, `C7xC7c: 7>6`) |
