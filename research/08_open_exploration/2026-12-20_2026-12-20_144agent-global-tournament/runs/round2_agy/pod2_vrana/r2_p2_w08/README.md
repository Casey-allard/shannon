# `r2_p2_w08` — Asymmetric $C_7$-vs-$\overline{C_7}$ Curvature-Split Entropy Functional

- **Pod:** `pod2_vrana`
- **Status:** `killed` (0 proof-verified survivors; `is_candidate: false`, `gate_passed: false`)
- **Closest Closed Buckets:** `[3, 7, 13, 29, 32, 36, 37]` (strictly distinct from Bucket 36 polar-paired `F5_polar_KL`, anti-S tilted-exp, quantum Rényi $\min 2^{H_\alpha(M/n)}$, and differential $P_\lambda$ splitting; none use Buckets 1–37 or the 3 Round-2 exclusions)
- **Target Tested:**
  - Map §4 exact $P_6 \to u$ jump bounds: `j(C7) < 0.145207` bits (and `>= 0.119396` at $\Theta_{\mathrm{LB}} = 3.258840066218353$), `jbar(Cbar7) > 0.077186` bits (forced `>= 0.102996`, C5-cap `<= 0.160964`), non-polar sum `j_sum != log2(7/6) = 0.222392`.
  - Gate v8 Species 2 constraints (19 keys), specifically `Cbar9 <= Cbar7`, `P6 = 3`, `C9^2 >= 18`, `C13^2 >= 39`, `Pet >= 4`, `Pet * Petbar >= 10`, plus Vrana Axiom 3 and `C_5 ⊠ K_2`, `C_7 ⊠ K_2`, `Cbar_7 ⊔ K_1`, `Paley(17)`.

## Exact Baseline Anchor (`CLARABEL`, verified in `script.py` → `output.json`)

- `F_TH(C7, P6) = 1.584962501`, `F_TH(C7, u) = 1.730169178`, `j_C7_theta = 0.145206677`
- `F_TH(Cbar7, P6) = 1.000000000`, `F_TH(Cbar7, u) = 1.077185744`, `j_Cbar7_theta = 0.077185744`
- Polar-paired sum: `j_sum = 0.222392422 = log2(7/6)`

## 1. Proved (Written Proofs) & Computer-Assisted (Exact Arithmetic)

1. **Theorem 1 — 2D $(\vartheta(G), \vartheta(\overline{G}))$ Subadditive Entropy No-Go & Finite `C_5 ⊠ K_2` Killer (`verify_theorems.py` → `theorems_output.json`, `probe_deep.py` → `deep_output.json`):**
   - For any functional $\phi(G) = 2^{\psi(x, y)}$ of $(x, y) = (\log_2 \vartheta(G), \log_2 \vartheta(\overline{G}))$ alone (including all `C_ET(G; γ)` entropic-tilt corners $g(x, y)$ evaluated on $a_{\mathrm{unif}}$ that satisfy $\phi(K_m)=1$, $\phi(\overline{K}_m)=m$), subadditivity on $\mathbb{R}_+^2$ yields $\psi(x, y) \le \psi(x, 0) + \psi(0, y) = x = \log_2 \vartheta(G)$ for all $(x, y) \in \mathbb{R}_+^2$, forbidding $\phi(\overline{C_7}) > \vartheta(\overline{C_7})$ even without assuming $\phi(C_5) = \sqrt{5}$.
   - **Explicit 10-vertex killer (`C_5 ⊠ K_2`):** For `deg1_asym` ($g(x, y) = xy(x-y)/(x^2+y^2)$), $C_5$ gives $g=0$ ($\phi=\sqrt{5}$), $K_2$ gives $g=0$ ($\phi=1$), while $C_5 \boxtimes K_2$ has $(x, y) = (\log_2\sqrt{5},\; \log_2\sqrt{5}+1)$, giving $g = -0.416910439 < 0$ and $\phi(C_5 \boxtimes K_2) = \sqrt{5}\,e^{+0.416910\gamma} > \sqrt{5} = \phi(C_5)\phi(K_2)$ for **every** $\gamma > 0$ (excess `+0.037602` at $\gamma=0.04$, `+0.047101` at $\gamma=0.05$). Moreover, $g(y, x) = -g(x, y)$ forces the polar-paired sum $j(C_7)+\bar{j}(\overline{C_7}) = \log_2(7/6)$.

2. **Theorem 2 — Unconditional All-Convex 4D $(\vartheta, \overline{\vartheta}, \bar{\chi}_f, \chi_f)$ No-Go (`verify_theorems.py` → `theorems_output.json`):**
   - Let $d_1(G) = \log_2(\bar{\chi}_f(G)/\vartheta(G))$ and $d_2(G) = \log_2(\vartheta(\overline{G})/\chi_f(G))$. For **any** positively-homogeneous convex function $\Psi: \mathbb{R}^2 \to \mathbb{R}$ (every $\max_{i=1..k}(p_i d_1 + q_i d_2)$ for any $k \ge 1$), set $\phi(G) = \vartheta(G)\,2^{\Psi(d_1(G), d_2(G))}$.
   - Take a supporting linear functional $(p, q) \in \partial\Psi(a, -a)$ at $C_5$ ($a = \log_2(\sqrt{5}/2) > 0$). By sublinearity, $\Psi(a, -a) = (p-q)a$ and $\Psi(2a, 0) \ge 2pa$.
   - Gate 1 (`C_5^2 <= C_5^2`): $2pa \le \Psi(2a, 0) \le 2\Psi(a, -a) = 2(p-q)a \implies q \le 0$.
   - Gate 2 (`C_5 >= sqrt(5)`): $(p-q)a \ge 0 \implies p \ge q$.
   - At $C_7$, $(u_7, v_7) = (\log_2(3.5/\vartheta(C_7)),\; \log_2(3/\vartheta(C_7))) = (+0.077185744,\; -0.145206677)$ satisfies $u_7 > 0$ and $u_7 + v_7 = \log_2(21/(2\vartheta(C_7)^2)) = -0.068020933 < 0$.
   - **Exact rational certification:** From $\rho^3 - \rho^2 - 2\rho + 1 = 0$ ($\rho = 2\cos(\pi/7)$), 80-step `Fraction` bisection certifies $\vartheta(C_7)^2 - 10.5 \ge 0.506915699 > 0$, hence $u_7 + v_7 < 0$ unconditionally.
   - Therefore $\Psi(u_7, v_7) \ge pu_7 + qv_7 \ge q(u_7 + v_7) \ge 0 \implies \phi(C_7) \ge \vartheta(C_7)$ for **every** positively-homogeneous convex $\Psi$.

3. **Theorem 3 — Single-Term 4D Linear $L_{p,q}$ Contradiction (Verified in `probe_deep.py` & `verify_theorems.py`):**
   - `Kbar_2 = 2` and `K_2 = 1` restrict every 4D linear functional to $L_{p,q}(G) = \log_2\vartheta(G) + p\,d_1(G) + q\,d_2(G)$.
   - Gate 3 ($p\delta_7 - q\bar{\delta}_7 < 0$ and $-p\bar{\delta}_7 + q\delta_7 < 0$) yields $q(\delta_7^2 - \bar{\delta}_7^2) < 0$. Since $\delta_7^2 - \bar{\delta}_7^2 = -0.015127340 < 0$ (equivalent to $\vartheta(C_7)^2 > 21/2$), Gate 3 forces $q > 0$.
   - `C_7 ⊠ Cbar_7` submultiplicativity alone gives $0 \le -q\log_2(7/6) \implies q \le 0$ (and `C_5^2` alone gives $0 \le -q\log_2(5/4) \implies q \le 0$). Exact contradiction; confirmed by exact HiGHS LP ablation (`max_eps = 0.0`, locking `(a,b,c,d)=(1,0,0,0)` whenever `C_7 ⊠ Cbar_7` is kept).

## 2. Numerical & Killed Families (8 Families Tested)

| Family | Best / Representative Result | Map §4 Jumps `(j_C7, j_Cbar7, j_sum)` | First / Key Kill |
|---|---|---|---|
| **F1:** Non-polar power-mean `TH(Gbar)` ($p \in \{-1,-0.5,0,0.5,1,2\}$) | Uniform `phi_C7=3.317667`, `phi_Cbar7=2.109916` for all $p$ | `(0.145207, 0.077186, 0.222392)` | Vertex-transitivity locks $b^*=c\mathbf{1}$ at uniform $P=u$ (only intermediate $\lambda\in(0,1)$ shift). |
| **F2:** Primal matrix Rényi $n2^{-S_\alpha(X_{\mathrm{th}})}$ ($\alpha\in\{0.5,1,2\}$) & entrywise/Born $2^{H(V\|U)}$ | `phi_S1`: `C7=2.4339, Cbar7=1.5193` (`14/37`); `phi_ent_cond`: `C7=4.6073` (`30/37`); `phi_born_cond`: `C7=3.9063` (`31/37`) | `phi_S1`: `(0.1398, -0.3966)`; `phi_born_cond`: `(0.1467, 0.3400)` | `phi_S1/S2/S05` fail `lb.C7` (supermultiplicative lower side); `phi_ent_cond` & `phi_born_cond` exceed $\vartheta(C_7)$ (`lb.P3`, `mono.P6_le_Kbar_3`). |
| **F3:** Entropic-tilt corner `deg1_asym` / `deg1_asym_l1` / `deg3_asym` / `p2q1` / `dp_xy_sqrt` | `deg1_asym:γ=0.05`: `32/37`, `P6=3, C5=√5, C7=3.269421, Cbar7=2.141052, Cbar9=2.108766<=Cbar7, ax3_viol=0` | `(0.124073, 0.098320, 0.222392)` (polar-paired!) | `lb.C13` (`6.2299 < √39`, `-0.015098`), `j_Cbar7 < 0.102996`, **and** `C_5 ⊠ K_2 = 2.283169 > 2.236068` (excess `+0.047101`, Theorem 1). `deg3_asym:γ=0.01` (`34/37`) fails `lb.C13` (`-0.124823`) and `ax3` (`Cbar9_le_Cbar7`). |
| **F4:** Triangle-density asymmetric corner (`tri_only`, `tri_log`, `tri_vs_edge`) | `tri_only:β=1.0`: `32/37`, `C7=3.317667, Cbar7=2.1533` | `(0.145207, 0.106629)` | `tri_only/tri_log` fail `mono.P6_le_Kbar_3` & strict `C7 < vartheta`; `tri_vs_edge` fails `submult.C5_sq` / `lb.C7`. |
| **F5:** Sinkhorn / entropic-OT (`K_G`, `K_Gbar`, `X_th`) & DFT ent-reg Lovász SDP | `sinkhorn_Xth`: `C5=2.9175, C7=4.6073, Cbar7=2.8761` (`30/37`); DFT `eps=1.0`: `C7=3.1753, Cbar7=2.0583` | exceeds $\vartheta$ (Sinkhorn) / drops both (DFT `eps>0`) | Sinkhorn `K_Gbar`/`X_th` fail `lb.P3` & `C7 < vartheta`; `K_G` dual fails `lb.C7`; DFT `eps>0` drops `Cbar7` below $\vartheta(\overline{C_7})$ & `C5` below $\sqrt{5}$. |
| **F6:** True $\bar{\chi}_f$ geometric mix & asymmetric curvature split ($\kappa \in \{0.1,0.25,0.5,0.75\}$) | `asym_split:κ=0.5`: `P6=3, C5=√5, C7=3.260219, Cbar7=2.180403, Cbar9=2.162418<=Cbar7, C13=6.325816>=√39` (**in Map §4 window!**) | **`(0.120006, 0.124595, 0.244601)`** (`non_polar_gap=+0.022208`) | `26/37`: killed by **`lb.C9_sq` (`17.758041 < 18`, `-0.241959`)**, **`lb.Pet` (`3.708549 < 4`, `-0.291451`)**, and **`cd.Pet_Petbar` (`9.271372 < 10`, `-0.728628`)**. Pure `geo_a=0.5` gives `C7=3.407614 > vartheta(C7)`. |
| **F7:** 4D linear & max-of-2 `(vartheta, vartheta_bar, chi_bar_f, chi_f)` LP/search | Exact HiGHS LP: `full`, `drop_C5xK2_C7xK2`, `drop_C7sq`, `drop_C5sq_C7sq_C9sq` all give `max_eps = 0.0` | `(0.145207, 0.077186, 0.222392)` | Killed unconditionally by Theorems 2 & 3; 300-start Nelder–Mead max-of-2 search found best penalty `0.003063 > 0`. |
| **F8:** Tsallis-$q$ `deg1_asym` tilt ($q \in \{0.5,0.75,1.0,1.5,2.0,3.0\}$, $\gamma=0.04$) | `q=0.5`: `non_polar_gap=+0.056701` (`j_C7=0.163003, j_Cbar7=0.116090`); `q=2.0`: `non_polar_gap=-0.024079` | `q=0.5`: `(0.163003, 0.116090, 0.279093)` | `q<1` fails `C7 < vartheta` & `C_5 ⊠ K_2` (`+0.038763`); `q>1` fails `Cbar7 > vartheta(Cbar7)` (`j_Cbar7=0.064365`). |

*(Note: initial `script.py` draft accidentally used `inds` instead of `clqs` in `solve_theta_bar_qstab_lp`; fixed to exact `scipy.optimize.linprog` fractional clique cover LP and re-run so `script.py` and `output.json` match cleanly.)*

## Files

- `script.py` / `output.json` — Families 1–6 across all 19 Gate v8 graphs + Map §4 anchor + co-homomorphism checks (all SDPs `CLARABEL`, `optimal`, `0` warnings under `-W error`, `16.64s`).
- `probe_deep.py` / `deep_output.json` — Exact `C_5 ⊠ K_2`, `C_5 ⊠ C_7`, `Cbar_7 ⊔ K_1`, `Paley(17)` killers, Family 8 Tsallis-$q$ tilts, fixed true-$\bar{\chi}_f$ Family 6, and 4D LP ablation (`0.39s`).
- `verify_theorems.py` / `theorems_output.json` — Exact `Fraction` certification of $\vartheta(C_7)^2 > 21/2$ in $\mathbb{Q}(\rho)$ and automated checks for Theorems 1–3.
- `submission.json` — Structured tournament submission record.
