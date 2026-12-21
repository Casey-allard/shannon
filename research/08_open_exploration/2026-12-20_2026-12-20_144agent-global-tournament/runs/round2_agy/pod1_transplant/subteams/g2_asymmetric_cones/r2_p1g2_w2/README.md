# `r2_p1g2_w2` — Breaking Bucket 36 Polar-Reciprocal `C_7^2` Trap

- **Pod:** `pod1_transplant` / **Subteam:** `g2_asymmetric_cones`
- **Status:** `killed` (zero valid all-axiom non-polar-paired corners survived; contains proved structural theorem + exact LP/graph certificates + Gate v8 loophole finding)
- **Candidate:** `is_candidate: false`, `gate_passed: false`
- **Closest Closed Buckets:** `[1, 3, 10, 27, 36, 37]` (Bucket 27 `theta_3` used strictly as a diagnostic benchmark, never proposed)
- **Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py` (~28s, exit `0`, zero warnings)

---

## 1. Proved (Written Proofs)

1. **Generalized Bucket 36 Polar-Paired Reciprocal Theorem (repaired graph identity):**
   Prior `p2_w19` `F5_polar_KL` enforced `f(Cbar_7^2) := 49 / f(C_7^2)`, conflating `Cbar_7^2` with `comp(C_7^2)`. In fact, `K_49` (`1176` edges) partitions cleanly into `E(C_7^2) = 196`, `E(Cbar_7^2) = 588`, and `Mixed = 392`, so `Cbar_7^2 ⊆ comp(C_7^2)` is a strict spanning subgraph (`392` extra edges; verified exactly).
   For **any** polar-paired (`C(Gbar) = C(G)^o`), spanning-subgraph monotone, valid (`C(G) ⊆ STAB(G)^o`), Kronecker-closed corner family:
   - `Cbar_7^2 ⊆ comp(C_7^2) => f(comp(C_7^2)) <= f(Cbar_7^2)`.
   - Polarity on vertex-transitive `C_7` and `C_7^2` gives `f(C_7) f(Cbar_7) = 7` and `f(C_7^2) f(comp(C_7^2)) = 49`.
   - Therefore `R(C_7) := (f(C_7^2)/f(C_7)^2) * (f(Cbar_7^2)/f(Cbar_7)^2) = f(C_7^2) f(Cbar_7^2) / 49 >= 1`.
   - Together with Kronecker closure (both ratios `<= 1`), this locks **`R(C_7) = 1`**, exact multiplicativity on both `C_7^2` and `Cbar_7^2`, and `f(Cbar_7^2) = f(comp(C_7^2))`.
2. **Exact Non-Polar Slack Law:**
   Dropping polar pairing so `f(C_7) f(Cbar_7) = 7(1 + delta)` (`delta > 0`) while keeping `f(C_7^2) f(Cbar_7^2) >= 49` lowers the floor to:
   `R(C_7) >= (1 + delta)^{-2}` (equivalently `delta >= R(C_7)^{-1/2} - 1`).
3. **Exact Algebraic Kill of Twin-Invariant Ratio Families:**
   For `f(G) = vartheta(G) * (alpha/vartheta)^s * (chi_bar_f/vartheta)^t`:
   - `C_5^2 <= C_5^2` forces `s <= 0` (`alpha(C_5^2) = 5 > 4`).
   - `C_5 >= sqrt(5)` forces `|s| >= |t|` (since `log(vartheta/alpha) = log(chi_bar_f/vartheta) = 0.111572` on `C_5`).
   - On `C_7`, `log(vartheta/alpha) = 0.100650 > 0.053501 = log(chi_bar_f/vartheta)`, so every `|s| >= |t|` forces `f(C_7) >= vartheta(C_7)`.
   - Adding any nonzero `omega(G)^d` factor breaks twin-blowup invariance `f(K_2 x C_7) = f(C_7)` because `omega(K_2 x C_7) = 4 = 2*omega(C_7)` while `alpha, vartheta, chi_bar_f` are unchanged.

---

## 2. Exact Arithmetic & Verified Graph Checks

- **Exact `K_49` edge partition:** `E(C_7^2) = 196`, `E(Cbar_7^2) = 588`, `Mixed = 392`, `sum = 1176`; `comp(C_7^2) = 980`, `comp(Cbar_7^2) = 588`.
- **Exact branch-and-bound `alpha`/`omega`:** `alpha(Cbar_7^2) = 4` (`omega = 9`), `alpha(Cbar_7 sqcup K_1) = 3` (`omega = 3`), `alpha(Paley(17)) = omega(Paley(17)) = 3`, `alpha(K_2 x C_7) = 3`, `omega(K_2 x C_7) = 4`.
- **`Paley(17)` self-complementarity:** verified via `x -> 3x (mod 17)`.
- **14 verified Vrana co-homomorphism maps (`G <= H <=> hom Gbar -> Hbar`):**
  - `Cbar_7 sqcup K_1 <= C_9` `[2,4,2,4,2,4,6,0]`, `<= Pet` `[1,2,1,2,1,2,3,0]`, `<= Paley(17)` `[3,10,3,10,5,11,6,0]`
  - `K_2, Kbar_3, C_5, Cbar_7, Cbar_9, Petbar <= Cbar_7 sqcup K_1`
  - `Cbar_7 <= Paley(17)` `[0,3,0,3,0,3,10]`, `Cbar_9 <= Paley(17)` `[0,3,0,3,0,3,0,3,10]`, `Petbar <= Paley(17)` `[0,0,0,0,3,3,3,10,10,10]`
  - Twin equivalence: `C_7 <= K_2 x C_7` `[0..6]` and `K_2 x C_7 <= C_7` `[i%7 for i in 0..13]`
- **Exact rational LP extreme points (22-graph polytope, HiGHS verified):**
  - Polar (`C_7*Cbar_7 = 7`) + `C_7^2*Cbar_7^2 >= 49`: min `R = 1.00000000`.
  - Polar w/o `C_7^2*Cbar_7^2 >= 49`: min `R = 40/49 = 0.81632653`.
  - Non-polar + `C_7^2*Cbar_7^2 >= 49`: min `R = 36/49 = 0.73469388` (with `C_7 <= vartheta - 0.01`: `0.82261930`).
  - Non-polar free (no `C_7^2*Cbar_7^2 >= 49`): min `R = 1440/2401 = 0.59975010`.
  - Slack curve matches `delta = R^{-1/2} - 1` to `~1e-16` (`R <= 0.99: delta >= 0.005038`, `0.95: 0.025978`, `0.90: 0.054093`, `0.80: 0.118034`, `0.70: INFEASIBLE`).
- **POD1C refutation check:** `c = 1/3.258840066218353 = 0.30685765`, `c * vartheta(C_7) = 1.01805156 > 1` (excess `+0.01805156`).

---

## 3. Numerical (Dual-Solver `CLARABEL` vs `SCS`)

Lovasz `vartheta` verified with primal/dual `CLARABEL` (`status=optimal/optimal`, `duality_gap <= 3.88e-8`, `max_eq_residual <= 8.05e-14`) and cross-checked with `SCS` (`|CLARABEL - SCS| <= 4.24e-8`):
- `C_5 = 2.23606798`, `C_7 = 3.31766721`, `Cbar_7 = 2.10991627`, `Cbar_7 sqcup K_1 = 3.10991626`, `Paley(17) = 4.12310566`, `K_2 x C_7 = 3.31766721`, `C_7 x Cbar_7 = 7.00000004`.
  *(Note: raw `min_dual_eig` spans `-6.40e-9` to `+3.51e-11`, reported transparently; no SDP candidate is claimed.)*
- **Bucket 27 diagnostic (`1 + vartheta(Nbar(0))`, non-polar, NOT a candidate):** `C_5 = 2.0`, `C_5^2 = 5.0`, `C_7 = 3.0`, `Cbar_7 = 2.0` (`C_7*Cbar_7 = 6 < 7`), `C_7^2 = 10.74768246`, `Cbar_7^2 = 4.26742609`, `C_7 x Cbar_7 = 7.0` (`SCS`, sandwich-exact; `CLARABEL` flagged `optimal_inaccurate` on the 34-vertex subgraph), `Paley(17) = 3.34314575`, giving `R(C_7) = 1.27403 > 1` (supermultiplicative on `C_5^2`, `C_7^2`, `Cbar_7^2`).

---

## 4. Killed Families & Gate v8 Loophole Finding

| Family | Best `R(C_7)` | Gate v8 Score | First Killing Axioms |
|---|---:|---:|---|
| **`F1` Decoupled non-polar divergences** (24 configs: KL, Burg, Hellinger, chi2, Tsallis `q=1.5, 2.0` × 4 budget scalings) | `0.97844` (`hellinger`, `const_lin`); `0.98470` (`kl`, `const_lin`) | `0/24` (`35–38/41`) | `sub.C7_sq` (18/24), `sub.C9_sq` (24/24), `lb.C13` (24/24); all 24 also fail `Cbar_7 sqcup K_1` additivity & `K_2 x C_7` twin-invariance. (`n_lin` flips `C7sq_r = 0.9800 < 1` onto `Cbar7sq_r = 1.0299 > 1`, `R = 1.0093 > 1`.) |
| **`F2` Non-polar `(omega/alpha)^{k±}` tilt** | `0.99580` (`kp=0.04, km=0.09`) | `41/41` at `kp=0.02, km=0.02/0.04` (**loophole!**) | Killed by `ext.twin.K2_x_C7_eq_C7`, `ext.sub.K2_x_C7`, `ext.add.Cbar7_u_K1` (Vrana P1), and `alpha`/`omega` oracle circularity; `kp >= 0.04` also kills `lb.C9` and `sub.C9_sq`. |
| **`F3` Twin-invariant gap corners** (`log(chi_bar_f/vartheta)`, `log(vartheta/alpha)`, `rho_twin`) | `1.000000` (`gap_cbf_th_asym`); `0.98952` (`rho_twin_pos`) | `41/41` (`gap_cbf_th_asym`, **loophole!**) | `gap_cbf_th_asym` is still locked at `R = 1` and dies on `K_2 x C_7` (via `sgn(alpha-omega)` branch) and `Cbar_7 sqcup K_1`. `rho_twin_neg` breaks all 4 `sub.*` checks; `rho_twin_pos` fails Gate 3. |
| **`F4` Minimal non-polar pyramid `K_r(C_7)` × shrunk `S_s(Cbar_7)`** | n/a (single-graph cap) | n/a | Survives `STAB(C_7^2)^o` (`10r^2 = 0.9416 <= 1`, universal max 2-row slice `alpha(K_2 x C_7) = 3 => 3r = 0.9206 <= 1`), needs `s <= 0.4700 < 0.4740 = 1/vartheta(Cbar_7)` at `3.29`, and fails `TH(C_7)^o` (`r*vartheta(C_7) = 1.0084 > 1` at `3.29`, `1.0181 > 1` at `3.25884`). |

**Actionable Gate Recommendation:** Gate v8 currently admits `alpha/omega`-branching decoys (`F2`, `F3`) at `41/41`. Adding three exact checks closes this loophole permanently:
1. `f(K_2 x C_7) == f(C_7)` (twin-blowup invariance, verified co-hom maps),
2. `f(Cbar_7 sqcup K_1) == f(Cbar_7) + 1` (Vrana disjoint-union additivity P1),
3. `f(Cbar_7^2) <= f(Cbar_7)^2` with `Cbar_7^2 >= 4`.
