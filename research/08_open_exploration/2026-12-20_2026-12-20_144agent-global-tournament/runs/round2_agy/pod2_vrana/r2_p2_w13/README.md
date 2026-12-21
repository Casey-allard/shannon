# `r2_p2_w13` — Non-Symmetric Dual-Corner Homotopies off $\operatorname{TH}(C_7)$ Avoiding Bucket 36

- **Pod:** `pod2_vrana`
- **Status:** `killed` (`is_candidate: false`, `gate_passed: false` — **0 valid surviving candidates**)
- **Closest Obstruction Buckets:** `[3, 10, 13, 36, 37]` (explicitly avoids Bucket 36's self-polar reciprocal law $C(\overline{G}) = C(G)^\circ$ by forcing $C(\overline{G}) \subsetneq C(G)^\circ$ directly)
- **Important Gate-v8 Diagnostic Finding:** The 2-parameter local-topology leaky SDP `H3(eps_hi_d3=0.005, del_hi_tri=0.70)` **passes all 59/59 executable Gate v8 checks** (`blindspot_gate_result.json`, `passed: true`, exit `0`, `1.35s`) as a **Gate-v8 blind-spot trap** (NOT a candidate), while being **provably killed** outside Gate v8's 19-graph list by `C_7^3`, `C_13^2`, `C_25` (and all odd cycles $C_n$ for $n > 2/e_3 + 1$), unclipped `P_6`, and Axiom 3 co-homomorphism pullback `C_7 <= C_9`.

---

## Files

- [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/script.py) — Families `H0`–`H7`, exact Cayley/SRG group-averaged LP solver (verified to `5.33e-15` vs. closed-form $\vartheta$ and `2.35e-07` vs. full `CLARABEL` SDP), and Gate v8 checker.
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/output.json) — Complete results for `H0`–`H7` (`30.68s`, zero warnings).
- [deep_h3_h6.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/deep_h3_h6.py) & [deep_output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/deep_output.json) — Exact Lovász optimal edge weights, all 10 verified Gate v8 co-homomorphism witnesses, dense `H3` sweep (`10x18` grid + `del_lo_tri` sweep), and `H6` sign analysis.
- [audit_h3_survivors.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/audit_h3_survivors.py) & [audit_h3_output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/audit_h3_output.json) — Adversarial kill suite for the 8 Gate-v8-passing `H3` parameter points (odd cycles `C_15..C_101`, `C_7^3`, `C_13^2`, `C_11 x Cbar_11`, `Cbar_7 u K_1`, `Paley(17)`, Axiom 3 `C_7 <= C_9` pullback, and full `CLARABEL` cross-checks).
- [blindspot_eval.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/blindspot_eval.py), [blindspot_manifest.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/blindspot_manifest.json), [blindspot_gate_result.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/blindspot_gate_result.json) — Executable Gate v8 blind-spot diagnostic (labeled `R2-P2-W13-H3-BLINDSPOT-KILLED`, **not** a candidate).
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w13/submission.json) — Structured submission record.

---

## Proved (Written Proofs)

1. **Exact Complement-Slack Geometry (`C(Gbar) != C(G)^o`):**
   Every valid Kronecker-closed corner family satisfies $C(\overline{G}) \subseteq C(G)^\circ$ (from the diagonal independent set $\Delta_n \subset G \boxtimes \overline{G}$). Breaking self-polarity means a strict inclusion $C(\overline{G}) \subsetneq C(G)^\circ$, equivalently positive complement slack $s_G = \log(\phi_C(G)\phi_C(\overline{G})/n) > 0$.
2. **`H3` Asymptotic Odd-Cycle Validity Kill (for every $e_3 > 0$):**
   On any odd cycle $C_n$ ($n \ge 7$), setting $M = I + e_3(J - I - A - A_2)$ gives non-DC eigenvalues $1 + e_3(-1 - 2\cos(2\pi k/n) - 2\cos(4\pi k/n)) \ge 1 - 5e_3 > 0$ (for $e_3 < 1/5$) and DC eigenvalue $\lambda_0 = 1 + (n-5)e_3$. Thus $\operatorname{raw\_t}_{H3}(C_n) \le \frac{n}{1 + (n-5)e_3} \to \frac{1}{e_3} < \infty$, strictly violating $\phi(C_n) \ge \alpha(C_n) = (n-1)/2$ for all sufficiently large $n$. Even when clipped with $\operatorname{STAB}(C_n)^\circ$ to $\alpha(C_n) = (n-1)/2$, this violates $\phi(C_n) \ge \Theta(C_n)$ (since $\Theta(C_{2k+1}) > k$ for all $k \ge 2$).
3. **`H3` Axiom 3 Co-homomorphism Pullback Violation (`C_7 <= C_9`):**
   The verified co-homomorphism $f : C_7 \le C_9$ given by $f = [0,1,2,3,4,5,7]$ maps the distance-2 non-edge $(6, 1)$ of $C_7$ to the distance-3 non-edge $(7, 1)$ of $C_9$. Because the optimal `H3` matrix on $C_9$ has $M_{C_9}[7, 1] = M_{C_9}[0, 3] = +e_3 > 0$, the pullback $f^*(M_{C_9})[6, 1] = +e_3 \neq 0$ violates `H3`'s distance-2 zero constraint on $C_7$.
4. **`H6` $\beta > 0$ Scalar-Collapse Identity:**
   In $Z = (1+\gamma)M + \beta(M \circ A)$ with $M_{ii}=1$, $M_{ij}=0$ on non-edges, $M \succeq 0$, and $Z \succeq \mathbf{1}\mathbf{1}^T/t \succeq 0$: when $\beta > 0$, $Z \succeq 0$ strictly dominates $M \succeq 0$ on negative eigenvalues and forces $\phi_{\gamma,\beta}(G) = \vartheta(G)/(1+\gamma)$ identically (pure scalar rescaling, no asymmetry between $C_7$ and $\overline{C_7}$).
5. **Exact Group-Averaged LP Equivalence:**
   For every finite abelian Cayley graph (`K_2`, `Kbar_m`, `C_4`, `C_5`, `C_7`, `Cbar_7`, `C_9`, `Cbar_9`, `C_11`, `Cbar_11`, `C_13`, `C_5^2`, `C_7^2`, `C_7^3`, `C_9^2`, `C_7 x Cbar_7`, `C_5 x C_7`, `Cbar_7^2`, `C_11 x Cbar_11`, `C_13^2`, `Paley(17)`) and Bose–Mesner SRG (`Pet`, `Petbar`), `H2`/`H3` reduce without loss to exact real-eigenvalue LPs; verified against full `CLARABEL` SDP to `max_diff = 2.35e-07` (baseline) and `5.54e-08` (`H3_e3_0.005_dt_0.70`, `min_dual_eig >= 3.12e-11`, `max_diag_residual <= 6.89e-13`).

---

## Exact / Computer-Assisted & Killed Summary

| Family | Mechanism (all break $C(\overline{G})=C(G)^\circ$) | Gate v8 Result | Exact Kill Mechanism |
|---|---|---|---|
| **H0** Tangent-cone LP | Model-free 19-graph first-order cone at $\phi=\vartheta$ | Feasible (`s_C7=0` and `s_C7>0`) | Poset-only: `C7_sq`, `C9_sq`, `Cbar9<=Cbar7` are slack at $\vartheta$; explicit corner law is what binds. |
| **H1** Invariant inflation | $\lambda(G)\operatorname{TH}(\overline{G}) \cap \operatorname{STAB}(G)^\circ$, 5–6 exponents | **Killed** | Strict co-hom monotonicity $\lambda(C_5) \ge \lambda(C_7)$ forces $\max\lambda(C_7) = 1.0$ (`max_log = 1.33e-15`). |
| **H2** Uniform non-edge leak | 4-param $(\varepsilon_-, \varepsilon_+, \delta_-, \delta_+)$ SDP | **Killed** (`0/8`) | Positive leak drops `C5 < sqrt(5)` (`2.1821` at `0.02`) and `C7 < 3.25884` (`3.1707`); negative leak collapses to $\vartheta$. |
| **H3** Local-topology leaky SDP | `(eps_hi_d3, del_hi_tri)` (dist $\ge 3$ leak + triangle-edge cap) | **8/180 pass Gate v8** (`blindspot_gate_result.json`: `59/59 PASS`, `1.35s`) | **Killed outside Gate v8** (table below): `C_7^3`, `C_13^2`, `C_n`, unclipped `P_6`, and Axiom 3 `C_7 <= C_9`. `del_lo_tri > 0`: `0/28` pass Gate v8. |
| **H4** Hadamard power $Y^{\circ p} \succeq 0$ | Primal $p \in [0.95, 2.0]$ & dual $p \in [0.8, 1.05]$ | **Killed** (`0/11`) | Restricting to $I+yA$ (Hoffman) already breaks `Cbar_7<=C_5` at $p=1$ (`2.5178 > 2.2361`); $p>1$ breaks `C5 >= sqrt(5)`; dual-side collapses `C7=3.0`. |
| **H5** Frustum / pyramid lift | `(t_g7, s_cl3)` by $\operatorname{girth}(G)\ge 7$ vs. $\omega(G)\ge 3$ | **Killed** (`0/20`) | `C_5^2, C_7^2, C_9^2, C_7 x Cbar_7` all have $\omega \ge 4$, so `(1+s_cl3)` hits products while `/(1+t_g7)` hits `C_7, C_9`, violating all 4 submultiplicativities simultaneously. |
| **H6** Hadamard-tilted Schur | $(1+\gamma)Y + \beta(Y\circ A) \succeq bb^T$, $Y \succeq 0$ | **Killed** | $\beta > 0$ collapses identically to scalar $\vartheta/(1+\gamma)$; $\beta < 0$ at $c_{\text{mid}}$ (`eps=0.02`) gives `C5=2.2334 < sqrt(5)`, `C7=3.3234 > vartheta(C7)`, `Cbar7=2.1063 < vartheta(Cbar7)`. |
| **H7** Isolated pair `(K(r_0), (1-s)TH(C_7))` | Direct corner-pair extreme-point check on $C_7 \boxtimes \overline{C_7}$ | Pair-only (no global $C(G)$) | Confirms Bucket 37 non-pinning: clears 4 extreme pairings (`diag=1.0`, `P6_apex=0.90425`, `edge x unif <= 0.9479`, `unif x clique3 <= 0.9206`) at `s_min = 1 - phi/vartheta`, but no tested global homotopy realizes it. |

### Exact `H3` Gate-v8 Blind-Spot Kill Table

| Config `(e3, dt)` | `C7` | `Cbar7` | `C7^3 raw_t` (`^{1/3}`) | `C13^2 raw_t` (`<39?`) | First `C_n` `< alpha` | `P6 raw_sdp` |
|---|---|---|---|---|---|---|
| `(0.005, 0.70)` *(Gate v8 59/59 PASS)* | `3.305869` | `2.212288` | `33.370058` (**`3.219479 < 3.25884`**) | **`35.250415 < 39`** | **`C25: 11.886957 < 12`** | **`2.990050 < 3`** |
| `(0.002, 0.70)` *(Gate v8 PASS)* | `3.312938` | `2.212288` | `35.189745` (`3.276967`) | **`38.495951 < 39`** | **`C41: 19.778365 < 20`** | `< 3` (Axiom 3 fails) |
| `(0.001, 0.70)` *(Gate v8 PASS)* | `3.315301` | `2.212288` | `35.841226` (`3.297066`) | `39.714809` | **`C51: 24.915607 < 25`** | `< 3` (Axiom 3 fails) |
| `(0.0005, 0.701938)` *(Gate v8 PASS)* | `3.316484` | `2.210249` | `36.176096` (`3.307302`) | `40.353648` | **`C81: 39.739885 < 40`** | `< 3` (Axiom 3 fails) |

*(Note: All 10 Gate v8 co-homomorphism maps were verified `True` explicitly in `deep_h3_h6.py` + follow-up check, including `C7 <= Pet` via `[0, 0, 1, 1, 2, 2, 3]`, `Cbar7 <= C5` via `[0, 2, 4, 2, 4, 1, 3]`, and `C5 <= C7` via `[0, 1, 2, 4, 5]`.)*

### Recommendation for Pod 6 (Gate v9 Hardening)
`H3(0.005, 0.70)` exposes a concrete Gate v8 blind spot: **local-topology SDP relaxations with `STAB^o` clipping can clear all 19 Species 2 keys simultaneously**. Adding **(i)** unclipped validity check on `P6` (`raw >= 3`), **(ii)** `C13_sq >= 39` (and/or `C7_cube >= 33` / `>= Theta_LB^3`), **(iii)** a large odd cycle `C25 >= 12` (or `C41 >= 20`), and **(iv)** explicit Axiom 3 co-homomorphism pullback `C7 <= C9` closes this trap immediately.
