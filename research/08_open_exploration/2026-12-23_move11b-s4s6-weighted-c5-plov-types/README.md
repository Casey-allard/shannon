# Move 11b (`T1-C4-2` Surviving Sliver, Seam `S4 × S6`) — Weighted `C_5[q]^2` Moment Hierarchy at `p*_Lov` & Complete `n = 5..7` Full-Support `C_5^n[T_P]` Atlas

**Date:** 2026-12-23 · **Status:** closed (`PASS 32/32`, zero shared code)  
**Seam:** `S4 × S6` (post-Step-19 `Thm D2` erratum: `P* <= H_6[w] <= C_7^5` is a **lower-bound** sandwich; `C = lam => Theta(C_7) >= 3.2589102 > C23`)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (Lean LB `3.258840066218353`; **both branches open**)

## 1. Part A — Weighted `C_5[q]` & `C_5[q]^2` Moment Hierarchy (`N = 5, 25`)

All `alpha_w(C_5[q])`, `alpha_w(C_5[q]^2)`, primal/dual `theta_w(C_5[q])`, `p*_Lov` Marton identity (`exp(lam(p*_Lov) + E[ln q]) == theta_w`, `< 1e-7`), and coupled weighted `vartheta_3^{S_3}(C_5[q]^2)` (`CLARABEL` `1e-9`, `26×26` `M_1` + `50` vertex localizers) are exact/tight. Note that `Las_2(C_5[q]^2)` (`226×226` PSD block) used `SCS(eps=1e-7, max_iters=15000)` because single-threaded `CLARABEL` exceeded `120 s` on `226×226`.

| Weighting | `alpha_w1` | `theta_w1` | `alpha_w2` | `Las_2` (`SCS`) | `vartheta_3^{S_3}` (`CLARABEL`) | `theta_w^2` | `lam(p*_Lov)` | `exp_q` (`q/|q|`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`uniform` `(1,1,1,1,1)`** | `2` | `2.236068` | **`5`** | `5.000000` (`0.22 s`) | **`5.000000`** | `5.000000` | `0.804719` | `2.2361` |
| `q_22223` `(2,2,2,2,3)` | `5` | `5.090521` | **`25`** | `25.000000` (`0.83 s`) | **`24.999982`** | `25.913399` | `0.745977` | `4.9571` |
| `q_34344` `(3,4,3,4,4)` | `8` | `8.247141` | **`65`** | `65.000000` (`1.00 s`) | **`64.999996`** | `68.015328` | `0.774518` | `8.1017` |
| **`P*` `(359,19,8,8,348)`** | `367` | `367.588558` | **`134,753`** | `134,684.26`* | **`134,752.931047`** | `135,121.347781` | `0.141752` | `366.8567` |
| **`P_R` `(327,316,8,8,19)`** | `335` | `335.590362` | **`112,289`** | `112,224.49`* | **`112,288.953113`** | `112,620.890766` | `0.152108` | `334.8628` |

*\*Honest solver note: On the ill-conditioned `P*` (`2,014×` weight ratio) and `P_R` (`1,671×` weight ratio) instances, `SCS` at `max_iters=15,000` under-converged by `-0.0510%` and `-0.0575%` respectively. Because `alpha_w2 <= Las_2 <= vartheta_3^{S_3}` holds unconditionally and `CLARABEL` nailed `vartheta_3^{S_3}` to `<= 5.1e-7` relative above `alpha_w2`, `vartheta_3^{S_3}` **and** `Las_2` are both provably tight at exact `alpha_w(C_5[q]^2)` (`25, 65, 134753, 112289`) across all 5 weightings.*

## 2. Part B — Complete Exhaustive `n = 5, 6, 7` Full-Support `C_5^n[T_P]` Atlas

All 5 `D_5`-distinct full-support types of `C_5^n` up to `n = 7` (100% sparse edge/clique-cover `HiGHS` MILPs, zero dense matrices `> 120 × 120`; `U5` `vartheta` cross-checked with dual SDP):

| Type | `n` | `N = |T_P|` | `|E|` | `alpha` (`opt`, `ub`) | `vartheta` | `e^{n lam(C_5,P)}` | `alpha / e^{n lam}` |
|---|---:|---:|---:|---|---:|---:|---:|
| **`U5` `(1,1,1,1,1)`** | `5` | `120` | `720` | **`25`** (`True`, `25.0`) | **`30.000000`** | `55.9017` | `0.4472` |
| **`P6` `(2,1,1,1,1)`** | `6` | `360` | `4,320` | **`45`** (`True`, `45.0`) | `45.0003` *(prior)* | `108.0000` | `0.4167` |
| **`P7a` `(3,1,1,1,1)`** | `7` | `840` | `16,800` | **`63`** (`True`, `63.0`) | — | `174.6471` | `0.3607` |
| `P7b` `(2,1,1,1,2)` *(adj. doublet)* | `7` | `1,260` | `38,430` | `>= 71` (`False`, `105.0`) | `104.9995` *(prior)* | `204.3781` | `>= 0.3474` |
| `P7c` `(2,1,2,1,1)` *(non-adj.)* | `7` | `1,260` | `28,350` | `>= 82` (`False`, `105.0`) | — | `251.8442` | `>= 0.3256` |

- **Exact finite finding:** `U5` (`n=5` uniform type class) has a strict gap `alpha(U5) = 25 < vartheta(U5) = 30` (both far below `5^{5/2} = 55.9017`), whereas `P6` has `alpha = vartheta = 45`. By Vrana Prop. 3.4, `vartheta(T_P)^{1/n} -> e^{lam(C_5, P)}` as `n -> infinity`; these finite `n <= 7` numbers are **not** asymptotic gap proofs and do **not** move the `Theta(C_7)` corridor.

## 3. Verification & Status
- [`move11b_weighted_c5.py`](move11b_weighted_c5.py) (`224.23 s`, `39.0 KB` JSON) -> [`checks/verify_move11b.py`](checks/verify_move11b.py): **`OVERALL: PASS | 32/32 checks passed | failed=0`** (independent dual Lovász SDP, independent graph builders, exact IS/multiset/conflict checks, `U5` dual `vartheta`).
- **Convocation 4 blueprint (`Move 10`, `Move 11a`, `Move 11b`) is now 100% CLOSED.** Next high-leverage move: **Convocation 5** (armed with `Move 10`'s `p_2*` bulk curve & `Delta_n(r) = -(1/n) E[ln q_X(X)]`, `Move 11a`'s exact `minrk_{F_2,F_3}(Q_H) >= 6`, and `Move 11b`'s exact `C_5[q]^2` closure) — or optional `wick` escalation (`d=7 I_{3686}` crossing, `Q_H 45v F_5`, `C_5[q]^3`).
