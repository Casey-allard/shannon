# p2_w23 — Asymmetric Rényi Min-Entropy Banach-Corner Search

**Pod:** `pod2_vrana`  
**Status:** `killed` (0 of 41 tested configurations across 5 families pass all Vrana axioms + Gates 1–3; `verify_candidate.py` exits `2` on the sharpest anti-S witness).  
**Closest closed buckets:** `[3, 4, 7, 13, 15]` (explicitly distinct from Bucket 3 Mghirbi–Douglas $\vartheta_\alpha$ and Bucket 7 classical channel entropy).

## Files
- [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w23/script.py) — Constructs and tests Families A–E across all 9 Species 2 keys and all 5 Vrana axioms (`6.9979s` runtime under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`).
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w23/output.json) — Complete numerical output for all 5 families.
- [evaluate.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w23/evaluate.py) & [manifest.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w23/manifest.json) — Gate evaluator for the sharpest Family A witness (`p2_w23_anti_s_tilted_exp_dual_th`).
- [gate_result.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w23/gate_result.json) — Executable output from `checks/verify_candidate.py`.
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w23/submission.json) — Structured tournament submission record.

## What Is Proved (Written Proof)
1. **Family A Validity & Co-homomorphism Criterion:** For $C_\psi(G) = \{b \in \mathbb{R}_+^V : \forall a \in \operatorname{TH}(G), \sum_v b_v \psi(a_v) \le 1\}$ with $\psi:[0,1]\to[0,1]$, $\psi(0)=0, \psi(1)=1$, Axiom 1 ($C_\psi(G) \subseteq \operatorname{STAB}(G)^\circ$) holds identically because $\mathbf{1}_I \in \operatorname{TH}(G)$. Axiom 3 (co-homomorphism contravariance) holds whenever $\psi$ is superadditive ($\psi(x+y)\ge \psi(x)+\psi(y)$) via pushforward $f_*(\operatorname{TH}(G))\subseteq \operatorname{TH}(H)$.
2. **Family C Uniform Sign-Symmetry Collapse:** For any vertex-transitive graph with uniform $b = c\mathbf{1}_n$ and optimal PSD Gram matrix $G_0$, the minimum-$\ell_2$-norm handle $c^* = \sqrt{c/\lambda_0}\,\mathbf{1}_n$ is strictly positive in the standard basis (and single-coordinate positive in the eigenbasis). Thus positive-vs-negative norm asymmetry ($\beta_+ \neq \beta_-$) has zero differential effect between $C_7$ and $\overline{C_7}$ at uniform distributions.
3. **Family D Exact Monotone Barrier:** For every $\alpha \in [0,\infty]$ and every PSD fitting matrix $M$ ($\operatorname{diag}(M)=1, M|_{\overline{E}}=0$), $p = \operatorname{eig}(M)/n$ is a probability vector, so $H_\alpha(p) \ge H_\infty(p) = \log_2(n/\lambda_{\max}(M))$. Hence $\min_M 2^{H_\alpha(M/n)} \ge \min_M n/\lambda_{\max}(M) = n/\vartheta(\overline{G}) = \vartheta(G)$ identically for all graphs $G$ and all $\alpha \ge 0$.
4. **Family E Functor Multiplicativity:** Since $I + A_{G \boxtimes H} = (I + A_G) \otimes (I + A_H)$, the asymmetric reference state $\sigma_G^{(p)} = |I + A_G|^p / \operatorname{Tr}(|I + A_G|^p)$ satisfies $\sigma_{G\boxtimes H}^{(p)} = \sigma_G^{(p)} \otimes \sigma_H^{(p)}$ exactly for all $p$.

## What Is Numerical & Killed
Baseline Lovász SDP values match exact constants: `C5 = 2.23606798`, `C7 = 3.31766720`, `Cbar7 = 2.10991626`, `C7_x_Cbar7 = 6.99999998`.

| Family | Best / Representative Config | Key Species 2 Values | Failed Axioms / Gates |
|---|---|---|---|
| **A (Tilted exp dual on $\operatorname{TH}(G)$)** | `convex_beta_1.0` | `C5=2.0, C7=3.0, Cbar7=2.0, C5_sq=5.0, C7_sq=10.0` | Killed: Gate 1 (`C5_sq, C7_sq`), Gate 2 (`C5 < sqrt(5)`), Gate 3 (`Cbar7`) |
| **A (Concave)** | `concave_beta_-1.0` | `C5=2.85225, C7=4.17997, Cbar7=2.88175` | Killed: Gate 3 (`C7 > vartheta`), Axiom 3 (`gap=-0.2449`) |
| **A (Logistic-S)** | `sshaped_beta_12_t0_0.46` | `C5=2.30134, C7=3.78529, Cbar7=2.00794` | Killed: Gate 3 (both), Axiom 3 (`gap=-0.2343`) |
| **A (Engineered anti-S)** | `anti_sshaped_amp_2.5_t0_0.455` (`verify_candidate.py` exit `2`) | `Kbar_2..4=2..4, C5=2.260121, C7=3.235153, Cbar7=2.601167, C5_sq=6.726236, C7_sq=14.581705, C7_x_Cbar7=9.609495` | **Passes** Validity, Gate 2, Gate 3, Complement Duality (`8.415175>=7`); **Killed** by Gate 1 (`C5_sq`, `C7_sq`, `C7_x_Cbar7` all exceed product) and Axiom 3 (`superadd gap=-0.219237`, `Cbar7 > C5`) |
| **B (Gibbs matrix-exp relaxation)** | `norm_lse_beta_25` | `Kbar_2=1.8999, C5=2.14560, C7=3.03648, Cbar7=2.05403, C7_x_Cbar7=6.3720` | Killed: Validity (`Kbar_2 < 2`), Gate 1, Gate 2, Gate 3 (`Cbar7`), Complement Duality; `tau=0` and `log2` modes infeasible |
| **C (Handle $\ell_p$ / Luxemburg)** | `lp:2.5` / `lux:0.5` | `lp:2.5`: `Kbar_2=1.7411, C7=2.24809, Cbar7=1.42970`; `lux:0.5`: `Kbar_2=5.0208, C7=24.89238` | Killed: `p>2` breaks Validity/Gate 1/2/CD; `p<2` & Luxemburg $\psi_{\beta_+}$ are strictly conservative (`C7 >> vartheta`) |
| **D (Quantum Rényi $2^{H_\alpha(M/n)}$)** | `alpha=2.0` (`opt_H2`) | `opt_H2`: `C5=2.777788, C7=3.769231, Cbar7=2.583726` | Killed: Gate 3 (`C7 > vartheta(C7)` for all $\alpha \in [0,\infty]$; matches $\vartheta$ at $\alpha=\infty$) |
| **E1 ($\operatorname{Tr}(\sigma_G^{-1} X)$)** | `p=0.25` | `Kbar_2=2.0, C5=5.14869, C7=8.01873, Cbar7=7.54620` | Killed: Gate 3 (`C7 >> vartheta(C7)`); `C5_sq - C5^2` is SDP tolerance (`1.9e-9` to `1.7e-6`, not claimed as violation); at `p=2.0`, `Cbar7=70 > 56.200=C7` |
| **E3 ($\vartheta \cdot n u^T \sigma_G^{(p)} u$)** | `p=-0.5` / `p=0.25` | `p=-0.5`: `C5=1.37524, C7=1.96323, Cbar7=0.98200`; `p=0.25`: `C5=2.75285, C7=4.13946, Cbar7=2.92152` | Killed: `p>0` fails Gate 3 (`C7 > vartheta`); `p<0` fails Gate 2, Gate 3 (`Cbar7`), and Complement Duality |

## Executable Gate Verification
`verify_candidate.py` ran cleanly in `<1s` and returned exit code `2` (`passed: false`), with exact `failed_checks`:
`["gate1.submultiplicative.C5_sq", "gate1.submultiplicative.C7_sq", "gate1.submultiplicative.C7_x_Cbar7"]`.
