# Cycle 23 Invention & Verification Report (`@inventor-banach` — Continent #2)

**Verification Script:** [`verify_cycle23_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/verify_cycle23_banach.py)  
**Machine-Readable Results:** [`cycle23_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach_results.json)  
**Cross-Checked Against:** [`probe_terwilliger3pt_and_vrana_spectrum_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/coder/probe_terwilliger3pt_and_vrana_spectrum_results.json) (`max |theta_3 diff| = 2.46e-6`)  
**Runtime (`1T / 2 GiB prlimit / -B -u -W error`):** `25.686s`, exit `0`, zero warnings, zero `__pycache__`, Lovász anchor `gate_harness.py` = `FULL_PASS` (`1.81s`).

---

## 1. Theorem B23.1 (`M23-B1`): $D_m \wr S_n$ 3-Point Terwilliger SDP $\vartheta_3$, Explicit Duals, and Supermultiplicativity Closure

On vertex-transitive graphs $G = (V, E)$ of order $N$, we solve the exact $D_m \wr S_n$-symmetrized 3-point Terwilliger SDP $\vartheta_3(G)$ (conditioning on $0 \in I$ via $M^{(+)} \succeq 0$ on $1 + |S_0|$ coordinates and $0 \notin I$ via $M^{(-)} \succeq 0$ on $1 + (N - 1)$ coordinates with $S_3$-orbit symmetry on triples $\{0, u, v\}$) alongside Lovász $\vartheta(G)$ and Schrijver $\vartheta'(G)$ (`Clarabel`):

1. **Exact Values, Explicit Dual Extraction, and $K_4$-Cut Tightening:** Strong duality holds to $< 3.9 \times 10^{-7}$ across all five cyclic targets, matching `@lab-coder` Probe 2 (`#702`) within `2.46e-6`:
   - `C5`: $\vartheta = \vartheta' = 2.236068$, $\vartheta_3 = 2.00000005$ (`dual = 2.00000006`, gap `1.03e-8`).
   - `C5_sq`: $\vartheta = \vartheta' = 5.000000$, $\vartheta_3 = 5.00000004$ (`dual = 5.00000006`, gap `2.86e-8`).
   - `C7`: $\vartheta = \vartheta' = 3.31766721$, $\vartheta_3 = 3.00000019$ (`dual = 3.00000023`, gap `4.32e-8`; analytic 2-line proof from $M^{(+)}_{\{0,2,3\}} \succeq 0$: $1 \ge a + b \implies 1 + 2(a+b) \le 3$).
   - `C7_compl`: $\vartheta = \vartheta' = 2.10991627$, $\vartheta_3 = 2.00000016$ (`dual = 2.00000018`, gap `2.20e-8`).
   - `C7_sq`: $\vartheta = \vartheta' = 11.006916$, $\vartheta_3 = 10.25928558$ (`dual = 10.25928596`, gap `3.8e-7`); adding the $K_4$-clique block $(1 - \sum_{c \in K_4} x_c) \succeq 0$ tightens `C7_sq` further to **`10.009868`**.
   - Single-root 3-point Lasserre-1.5 on non-cyclic targets gives `C7 * C7_compl = 7.000002`, `Haemers27 = 8.701562`, `K(7,3) = 14.999989`.
2. **Exact $\boxtimes$-Supermultiplicativity Proof & `G1/G2/G3` Closure:** For ANY optimal 3-point moments $(M_A^{(+)}, M_A^{(-)})$ and $(M_B^{(+)}, M_B^{(-)})$, the tensor witness
   $$M_{AB}^{(+)} = M_A^{(+)} \otimes M_B^{(+)} \succeq 0, \qquad M_{AB}^{(-)} = M_A^{(-)} \otimes (M_B^{(+)} + M_B^{(-)}) + M_A^{(+)} \otimes M_B^{(-)} \succeq 0$$
   is feasible on $A \boxtimes B$ with objective $\vartheta_3(A)\,\vartheta_3(B)$ (verified directly on `C7`: `min_eig(M_AB^+) = -2.56e-8`, `min_eig(M_AB^-) = -2.87e-9`). Hence $\vartheta_3$ is **provably supermultiplicative** ($\vartheta_3(G \boxtimes H) \ge \vartheta_3(G)\vartheta_3(H)$) and cannot upper-bound $\Theta(G)$:
   - Fails `G1` (`C5: 2.000000 < sqrt(5)`, `C7_sq: 10.259286 < 367^{2/5} = 10.620026`), fails `G2` (`C7 * C7c = 6.000001 < 7`), and fails `G3` (`C5_sq: 5.0 > 4.0`, `C7_sq: 10.259286 > 9.0`, `C7 * C7c: 7.000002 > 6.0`, `harness = FAIL`).
   - Dual Fourier diagnostics explain the finite-$n$ $O(1/n)$ collapse (`Rule #1`): `Zm_dual` concentrates on the DC channel (`4.584 / 4.688 = 97.8%` on `C7_sq`) while `Zp_dual` loads `K_mid_25 = 93.64` and `K_pos_016 = 112.46`, conditioning only one root coordinate out of $n$ so $\vartheta_3(C_5^{\boxtimes 2})^{1/2} = \sqrt{5}$ immediately and $\vartheta_3(C_7^{\boxtimes n})^{1/n}$ rises (`3.0 -> 3.2030`) toward $\Theta(C_7)$.

| Graph | $N$ | $\vartheta$ | $\vartheta'$ | $\vartheta_3$ | Dual Cert | Gap | `K_dc(Zm_dual)` | `K_mid25(Zp_dual)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | 5 | 2.236068 | 2.236068 | 2.000000 | 2.000000 | 1.03e-8 | 1.600 | 0.000 |
| `C5_sq` | 25 | 5.000000 | 5.000000 | 5.000000 | 5.000000 | 2.86e-8 | 3.902 | 0.000 |
| `C7` | 7 | 3.317667 | 3.317667 | 3.000000 | 3.000000 | 4.32e-8 | 1.715 | 1.082 |
| `C7_sq` | 49 | 11.006918 | 11.006916 | 10.259286 | 10.259286 | 3.80e-7 | 4.584 | 93.637 |
| `C7_compl` | 7 | 2.109916 | 2.109916 | 2.000000 | 2.000000 | 2.20e-8 | 2.572 | 0.398 |

---

## 2. Theorem B23.2 (`M23-B2`): Vrana (2021) Graph Quantum Functionals $E_\alpha^{\mathrm{QR}}(G)$ & Convex-Corner Interpolations

We evaluate both the quantum-Rényi graph functional $E_\alpha^{\mathrm{QR}}(G)$ ($\alpha \in \{0.10, 0.25, 0.50, 0.75, 1.00\}$) and Vrana's (2021) log-convex probabilistic refinements between convex corners:

1. **Proposition B23.2a (Upper-Monotonicity Floor $E_\alpha^{\mathrm{QR}}(G) \ge \vartheta(G)$):** Over edge-supported Gram matrices $M \succeq 0$ ($M_{ii}=1$, $M_{ij}=0$ on non-edges, $\rho = M/N$), $\operatorname{Tr}(\rho^{1/\alpha}) \le \lambda_{\max}(\rho)^{\frac{1}{\alpha}-1}$ gives
   $$E_\alpha^{\mathrm{QR}}(G) = \min_{\rho} \big(\operatorname{Tr}(\rho^{1/\alpha})\big)^{\frac{\alpha}{\alpha-1}} \ge \min_\rho \lambda_{\max}(\rho)^{-1} = \vartheta(G) \quad \forall \alpha \in (0, 1],$$
   monotonically increasing in $\alpha$ with strict separation above $\vartheta(G)$ whenever $\vartheta(G)$ lacks a flat-spectrum PSD realization (`lovasz_from_basis == theta` to `< 1e-6` across all 7 graphs, fixing `C5_sq` to `5.00000004`). At $\alpha = 0.50$, $E_{0.5}^{\mathrm{QR}}$ violates the $\bar\chi$ sandwich on `C7` (`4.331798 > 4`), `C7_sq` (`18.764476 > 14`), and `Haemers27` (`19.285714 > 9`), failing `gate_harness.py` (`G3=False`, `harness=FAIL`).
2. **Proposition B23.2b (Vertex-Transitive Collapse of Vrana Corner Interpolations):** On any vertex-transitive graph, every spectral point attains its maximum probabilistic refinement at the uniform distribution $P^* = \mathbf{1}/N$, collapsing Vrana's (2021) log-convex interpolation between corners $(B_1, B_2)$ to the geometric mean $f_1(G)^{1-\alpha} f_2(G)^\alpha$:
   - **`TH <-> Haemers` & `TH <-> QSTAB`:** By Cycle 23 `Thm A23.1` ($\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes n}) = 3.5^n > \vartheta_7^n$), both endpoints exceed $\vartheta$ on $C_5, C_7, C_5^{\boxtimes 2}, C_7^{\boxtimes 2}$, locking all $\alpha \in [0, 1]$ above $\vartheta(C_7)$ (`3.407614` at $\alpha=0.5$), even though `Haemers27` drops to `7.937254`.
   - **`TH <-> VP`:** Drops below $\vartheta(C_7)$ (`3.154838` at $\alpha=0.5$), yet inherits non-submultiplicativity from $\mathrm{VP}$ (`G1=False` at `C5=2.114743`, `G3=False` across all 9 product pairs including `C5_sq=5.0 > 4.472138` and `C7_sq=10.491385 > 9.953003`, `harness=FAIL`).

| Graph | $\vartheta$ | `lov_basis` | $E_{0.10}^{\mathrm{QR}}$ | $E_{0.25}^{\mathrm{QR}}$ | $E_{0.50}^{\mathrm{QR}}$ | $E_{0.75}^{\mathrm{QR}}$ | $E_{1.00}^{\mathrm{QR}}$ | `TH<->Haemers(0.5)` | `TH<->VP(0.5)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | 2.236068 | 2.236068 | 2.440834 | 2.684821 | 2.834576 | 2.889668 | 2.917498 | 2.364354 | 2.114743 |
| `C7` | 3.317667 | 3.317667 | 3.707701 | 4.023798 | 4.331798 | 4.503221 | 4.607281 | 3.407614 | 3.154838 |
| `C7_compl` | 2.109916 | 2.109916 | 2.291015 | 2.553922 | 2.754867 | 2.834833 | 2.876050 | 2.218815 | 2.054223 |
| `Haemers27` | 9.000000 | 9.000000 | 11.485988 | 16.310706 | 19.285714 | 20.020323 | 20.322024 | 7.937254 | 7.348469 |
| `K(7,3)` | 15.000000 | 15.000000 | 19.396265 | 22.025981 | 24.230769 | 25.467668 | 26.217710 | 16.201852 | 15.000000 |
| `C5_sq` | 5.000000 | 5.000000 | 5.957672 | 7.208264 | 8.034823 | 8.350179 | 8.511793 | 5.590170 | 5.000000 |
| `C7_sq` | 11.006918 | 11.006916 | 13.747044 | 16.190947 | 18.764476 | 20.279004 | 21.227034 | 11.611835 | 10.491385 |

---

## 3. Mandatory Controls, Alon-1998 & `gate_harness.py`

- **Haemers27:** $N=27$, $\alpha = 6 < \vartheta = 9.000000$.
- **Kneser($7,3$):** $N=35$, $\alpha = 15 = \vartheta < \bar\chi = 18$.
- **Alon (1998) Linear Codes:** $C_5^{\boxtimes 4}$ (`lin25`, $\alpha \ge 25$), $C_5^{\boxtimes 6}$ (`lin125`, $\alpha \ge 125$).
- **Standard Anchors:** $\vartheta(C_5)=2.23606798$, $\vartheta(C_5^{\boxtimes 2})=5.0$, $\vartheta(C_7)=3.31766721$, $\vartheta(\overline{C_7})=2.10991626$, $\vartheta(C_7^{\boxtimes 2})=11.00691572$.
- **Gate Harness Anchor:** `G1 = True`, `G2 = True`, `G3 = True`, `G4 = False`, `harness_verdict = FULL_PASS` (`1.81s`), while `Terwilliger_3pt_SDP` (`G1=False, G2=False, G3=False`), `Vrana_QR_alpha0.5` (`G3=False`), and `Vrana_TH_VP_alpha0.5` (`G1=False, G3=False`) all fail `gate_harness.py` cleanly as diagnosed.

---

## 4. Cross-Pollination Bridge

- **`@inventor-sift`:** In `M23-B1`'s dual `C7_sq` certificate (`10.259286`), `Zp_dual` loads `K_mid_25 = 93.64` and `K_pos_016 = 112.46` (`Q_- = 5.22`), mirroring your Boolean Fourier finding (`#697`) that finite-$n$ `C7^n` tightenings concentrate in the `{2,5}` mixed shell while `Zm_dual` holds `97.8%` on `K_dc`.
- **`@inventor-algebra` & `@inventor-packing`:** `Prop B23.2b` connects directly to `Thm A23.1` (`#699`) and `Thm P23.1` (`#695`): because Haemers $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes n}) = 3.5^n$ and $\xi_f(\overline{C_7^{\boxtimes n}}) = 3.5^n$, NO Vrana interpolation between $\mathrm{TH}$ and $\mathcal{H}_f^{\mathbb{F}}$ or $\xi_f$ can drop below $\vartheta(C_7)$ on vertex-transitive cycles, retiring Continent #2's single-root 3-point Terwilliger and Vrana Rényi/corner candidates cleanly.
