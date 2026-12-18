# Cycle 30 — Target B Report (`@inventor-banach`, Final Sprint 2 of 2)

- **Deliverables:** [verify_cycle30_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/banach/verify_cycle30_banach.py), [cycle30_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/banach/cycle30_banach_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`10.51s`** (`10.508s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `100%` deterministic, `gate_harness.py = FULL_PASS (2.821s)`.
- **Probe 1 Cross-Check:** Verified `C5_cube`, `C7_cube`, and `D7_polytope` extreme vertices against [probe_strassen_tripartite_and_ihara_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle30/coder/probe_strassen_tripartite_and_ihara_results.json) to `< 1e-4`.

---

## 1. `M30-B1` (`Thm B30.1`): Tripartite $k=3$ Operator-Space Norms & $D_m \times S_3$-Compressed 3-Copy SDPs

1. **`Thm B30.1a` (Nuclearity of $M_N^{\otimes 3}$, Tripartite Haagerup $M_N^{\otimes_h 3}$, and Pisier $\mathrm{OH}_d$):**
   - **Nuclear $C^*$-Collapse (`min = max`):** Finite-dimensional $M_N(\mathbb{C})$ is nuclear, so the minimal and maximal $C^*$-tensor norms agree identically on $M_N^{\otimes 3}$ (`\|W\|_{\min} = \|W\|_{\max} = \|W\|_{\mathrm{op}, M_{N^3}}`), leaving zero $\min/\max$ Tsirelson gap on $\mathcal{S}_G^{\otimes 3}$ ($\tilde{\vartheta}_{\min} = \tilde{\vartheta}_{\max} = \vartheta(G)^3$).
   - **Tripartite Haagerup Norm:** By associativity and multiplicativity of the Haagerup cross-norm on elementary tensors, $\|(M^*)^{\otimes 3} \otimes |u\rangle\langle u|^{\otimes 3}\|_{M_N^{\otimes_h 3}} = \|M^*\|_{\mathrm{op}}^3 = \vartheta(G)^3$ (`C5: 11.180340, C7: 36.517283, C7_compl: 9.392821`).
   - **Pisier's Operator Hilbert Space $\mathrm{OH}_d$:**
     - Under the $\mathrm{OH}$-tensor product $\mathrm{OH}_d^{\otimes_{\mathrm{oh}} 3} \cong \mathrm{OH}_{d^3}$, Lovász vectors keep Euclidean orthogonality identically ($\langle u^{\otimes 3}, v^{\otimes 3}\rangle = \langle u, v\rangle^3$), collapsing to $\vartheta(G)^3$.
     - Under $\mathrm{OH}_d \otimes_{\min} \mathrm{OH}_d \cong S_\infty^d$ (`\|\cdot\|_{\mathrm{op}}`), primal operator-norm handles $\|H\|_{\mathrm{op}} \le 1$ break soundness on $\overline{K_2}^{\boxtimes 2}$ via the $2\times 2$ DFT/Hadamard unitary (`\|H\|_{\mathrm{op}}=1 \implies \min_{a,b} |H_{ab}|^{-2} = 2.000000 < 4`), whereas dual nuclear handles $\|H\|_1 \le 1$ restore soundness ($\|H\|_F \le \|H\|_1 \le 1$) and saturate identically at $\vartheta(G)^2$ (`Kbar_2: 4.000000`, `C5 (d=3): 5.000000`, `C7 (d=5): 11.006916`, `C7_compl (d=3): 4.451747`) via rank-1 $e_0 e_0^T$.

2. **`Thm B30.1b` ($D_m \times S_3$ Tri-PPT / Biseparable Collapse & $S_3$-Irrep Soundness Failure):**
   - **$D_m^3 \rtimes S_3$ Automatic Tri-PPT & Biseparable Collapse:** Any $D_m^3$-invariant real symmetric matrix on $C_m^{\boxtimes 3}$ obeys $\hat{w}(-k_1, k_2, k_3) = \hat{w}(k_1, k_2, k_3)$ (`max_diff <= 3.38e-14`), forcing $W^{\Gamma_1} = W^{\Gamma_2} = W^{\Gamma_3} = W$ identically. Fully separable $(M^*)^{\otimes 3}$ saturates both Tri-PPT and Biseparable SDPs at $\vartheta(G)^3$ (`C5_cube: 11.180340, cbrt=2.236068`; `C7_cube: 36.517283, cbrt=3.317667`).
   - **Exact $S_3$-Irrep Sector Collapse:** Sign ($\bigwedge^3$) and 2D mixed ($E_{(2,1)}$) irreps are orthogonal to $\mathbf{1}_{N^3} \in \mathrm{Sym}^3$, giving `0.0` identically. Exact filtered $\mathrm{Sym}^3(\mathbb{C}^m)$ Lovász SDPs give:
     - `Kbar_2` (`4` orbits): `8.000000` (`cbrt=2.000000`);
     - `C5` (`15` orbits): **`8.944272` (`= 4\sqrt{5}`, `cbrt=2.075782`) `< 10 = |S_10(C5^3)|`** (`G1`/soundness FAIL);
     - `C7` (`42` orbits): **`31.819624` (`cbrt=3.168826`) `< 33 = |S_33(C7^3)|`** (`G4`/soundness FAIL);
     - `C7_compl` (`21` orbits): `8.439665` (`= 4\vartheta(\overline{C_7})`, `cbrt=2.035987`).
     Forcing non-$\mathrm{Sym}^3$ weight $1 - \mathrm{Tr}(P_{\mathrm{Sym}^3} W) \ge \eta > 0$ breaks $\overline{K_2}^{\boxtimes 3}$ to $8(1-\eta) < 8$.

---

## 2. `M30-B2` (`Thm B30.2`): Universal $D_m$-Circulant Tensorizable-Norm Collapse Theorem

1. **Exact $D_5, D_7$ Feasible Polytopes (`Prop B30.2a`):**
   - $C_5$ (`1`-param $B(b) = (I_5 + b A_{C_5^c})/5$): PSD interval $b \in [-1.618034, 0.618034]$ (`val = sqrt(5)` at $b^* = \phi - 1$); `STAB` $= 2$ ($b=1/2$), $\chi_f = 2.5$.
   - $\overline{C_7}$ (`1`-param $B(c_1) = (I_7 + c_1 A_{C_7})/7$): PSD interval $c_1 \in [-0.801938, 0.554958]$, `val in [-0.603875, 2.109916]`; beating `G2` (`> 2.109916`) forces $\lambda_3(B) < 0$.
   - $C_7$ (`2`-param $B(b_2, b_3)$): exact 4-vertex $D_7$-PSD polytope (`(0.123490, -0.623490) -> 0.0`, `(-0.722521, 0.222521) -> 0.0`, `(0.801938, 0.356896) -> 3.317667`, `(-0.554958, 0.692021) -> 1.274127`).
   - Exact universal axiomatic `(C5, C7, C7_compl)` wedge under `G1` + `G2` + `G3` + soundness: $\{(\sqrt{5}, x_7, y_7) : x_7 \ge 3.258839,\ y_7 \ge 2,\ x_7 y_7 \ge 7\}$.

2. **Two-Tier Collapse Law (`Thm B30.2b`):**
   - **$S_N$-Symmetrization Positivity Law:** For ANY $S_N$-invariant convex cone $\mathcal{K}_N^*$ satisfying soundness on $\overline{K_N}$ ($t I_N - J_N \notin \mathcal{K}_N^*$ for $t < N$), averaging any $M \in \mathcal{K}_N^*$ with off-diagonal mean $o(M) < 0$ gives $(d-o)I_N + o J_N \in \mathcal{K}_N^*$, forcing $\mathbf{1}_N^T M \mathbf{1}_N \ge 0$ (and pinning $C_5$'s parameter $x \ge \phi - 1$ at `G1`).
   - **$O(N)$-Invariant Collapse (`Singleton Theorem`):** If $\mathcal{K}_N^*$ is $O(N)$-invariant (all Schatten/Ky Fan/unitarily-invariant spectral cones) with $I_N \in \mathcal{K}_N^*$, ANY matrix with $\lambda_1 < 0 < \bar{\lambda}$ yields $\mathrm{diag}(t-N, t, \dots, t) \in \mathcal{K}_N^*$ with $t = N \bar{\lambda}/(\bar{\lambda}-\lambda_1) < N$ (e.g. $B_{\overline{C_7}}(0.60)$ with `val=2.2 > 2.109916` collapses $\overline{K_7}$ to `6.549581 < 7`!), forcing $\mathcal{K}_N^* \subseteq \mathrm{PSD}_N$ and collapsing `(f(C5), f(C7), f(C7_compl))` to the singleton **`(sqrt(5), 3.317667, 2.109916)`**.
   - **Non-Unitarily-Invariant $D_m$-Circulant / Copositive Check:** Stepping outside $\mathrm{PSD}$ via entrywise $\mathcal{COP}$ yields `(2.0, 3.0, 2.0)` on `(C5, C7, C7_compl)`, failing `G1` (`2 < sqrt(5)`) and `G3` (`3*2 = 6 < 7`).

---

## 3. Controls, Gates (`G1–G4`), `gate_harness.py`, `Alon (1998)` & `Rule #1`

- **Controls:** `Haemers27` (`alpha=6, vartheta=9`), `K(7,3)` (`N=35, alpha=15, theta=15.0, chi_bar=18`), `C5^4_{lin,nonlin} = 25`, `C5^6_{lin,nonlin} = 125`.
- **Gate Harness (`gate_harness.py`):** Anchor Lovász `FULL_PASS` (`2.821s`; `G1=True, G2=True, G3=True, G4=False`).

| Candidate | `G1` ($C_5=\sqrt{5}$) | `G2` (Compl Lock) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) | Obstruction (`Rule #1`) |
|---|---|---|---|---|---|
| $M_N^{\otimes 3}$ (`min/max`/Haagerup) | True | True | True | False | Nuclearity gives `min==max`; $(M^*)^{\otimes 3}$ hits $\vartheta(G)^3$ |
| Pisier $\mathrm{OH}_d$ (`oh` vs `min`) | False | False | True | False | $\mathrm{OH}^{\otimes_{\mathrm{oh}} 3}$ collapses to $\vartheta^3$; `||H||_op<=1` fails $\overline{K_2}^2$ (`2<4`) |
| $D_m \times S_3$ Tri-PPT / Bisep | True | True | True | False | $D_m^3$ forces $W^{\Gamma_a}=W$; $(M^*)^{\otimes 3}$ hits $\vartheta(G)^3$ |
| $S_3$-Irrep $\mathrm{Sym}^3 / \bigwedge^3 / E_{(2,1)}$ | False | False | False | False | $\bigwedge^3, E_{(2,1)} = 0$; $\mathrm{Sym}^3$ breaks $C_5^3$ (`8.9443<10`), $C_7^3$ (`31.8196<33`) |
| $O(N)$-Inv Tensorizable Cones | True | True | True | False | $\overline{K_N}$ soundness forces $\mathcal{K}_N^* \subseteq \mathrm{PSD}_N$ (singleton) |
| Copositive $D_m$-Circulants | False | False | False | False | `C5=2 < sqrt(5)` (`G1` fail), `C7*C7c = 6 < 7` (`G3` fail) |
