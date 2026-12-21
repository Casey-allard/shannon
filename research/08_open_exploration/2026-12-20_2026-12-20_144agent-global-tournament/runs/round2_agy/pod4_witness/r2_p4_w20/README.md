# r2_p4_w20 — Exact `Cbar_7 sqcup K_1` Refutation of `POD1C-FINITE-POSET-ANSATZ`

**Role:** `r2_p4_w20` (`pod4_witness`)  
**Verdict:** `refuted` (target: `POD1C-FINITE-POSET-ANSATZ` theta-default global extension; `is_candidate: false`, `gate_passed: false`)  
**Reproduce:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```

## 1. Graph & Exact Invariants (`G = Cbar_7 sqcup K_1`, 8 vertices)

- Vertices `{0,1,2,3,4,5,6}` form `Cbar_7` (14 edges, degree 4); vertex `7` is isolated `K_1` (degree 0). Degree sequence: `[4,4,4,4,4,4,4,0]`.
- Complement `Gbar = C_7 + K_1` (wheel `W_8`, 14 edges, degree sequence `[3,3,3,3,3,3,3,7]`).
- Independence numbers (exhaustive enumeration over `2^8 = 256` subsets):
  - `alpha(C_7) = 3` (counts `{0:1, 1:7, 2:14, 3:7}`)
  - `alpha(Cbar_7) = 2` (counts `{0:1, 1:7, 2:7}`)
  - `alpha(Cbar_7 sqcup K_1) = 3` (counts `{0:1, 1:8, 2:14, 3:7}`; witness `[0,1,7]`)
  - `alpha(C_7 + K_1) = 3` (counts `{0:1, 1:8, 2:14, 3:7}`; witness `[0,2,4]`)
  - `alpha(C_7 boxtimes G) = 10` (exact branch-and-bound; witness flat indices `[0,7,9,18,23,27,36,39,45,54]`)
  - `Delta = {(i,i) : i = 0..6}` (flat indices `[0,9,18,27,36,45,54]`) is an exact 7-vertex independent set in `C_7 boxtimes G`.
  - Fractional clique cover `chi_f_bar(G) = 7/3 + 1 = 10/3`.
- Co-homomorphisms (`H1 <= H2` iff `hom(H1bar -> H2bar)`, exact backtracking):
  - `Cbar_7 <= G` (witness `[0,1,0,1,0,1,7]` and inclusion `i -> i`), `K_1 <= G` (`[0]`), `G <= Kbar_4` (`[0,1,0,1,0,1,2,3]`).
  - `G <= Cbar_7`, `G <= C_5`, `G <= C_7`, `G <= Kbar_3` are all `false`.

## 2. Exact `Q(rho)` & `Z[rho]` Certificates (`rho = 2 cos(pi/7)`, `rho^3 - rho^2 - 2rho + 1 = 0`)

- Exact expressions and rational minimal polynomials:
  - `vartheta(C_7) = -1 + 6*rho - 2*rho^2` (`t^3 + 7t^2 - 49t + 49 = 0`) `= 3.3176672073940954...`
  - `vartheta(Cbar_7) = 5 + 2*rho - 2*rho^2` (`t^3 - 7t^2 + 7t + 7 = 0`) `= 2.1099162641747422...`
  - `vartheta(Cbar_7 sqcup K_1) = 6 + 2*rho - 2*rho^2` (`t^3 - 10t^2 + 24t - 8 = 0`) `= 3.1099162641747422...`
  - `vartheta(C_7 + K_1) = vartheta(C_7) = 3.3176672073940954...`
- Rational bracket on `rho` (90-step exact bisection, width `8.08e-29`): `rho = 1.8019377358048383...` (roots separated by `-2, -1, 0, 1, 2`).
- `POD1C` parameter: `c = 0.30685 = 6137/20000`, `1/c = 20000/6137 = 3.258921297050676...`, `7c = 42959/20000 = 2.14795`.
- **Exact product receipt:**
  - `c * vartheta(C_7) = (-6137/20000) + (18411/10000)*rho + (-6137/10000)*rho^2`
  - Exact rational interval: `[1.018026182588878115, 1.018026182588878115]` (`lo > 1` strictly).
  - Clean rational lower bound: `q(3317667/1000000) = -6318900820037/10^18 < 0 < 29 = q(4)`, so `(6137/20000)*(3317667/1000000) = 20360522379/20000000000 = 1.01802611895 > 1`.
  - Direct minimal-polynomial sign proof: `q(3) = -8 < 0`, `q(20000/6137) = -400229365703/231136413353 < 0`, `q(4) = 29 > 0`, proving `vartheta(C_7) > 1/c` identically over `Q`.
- **Exact `Z[rho]` primal certificate for `b* = (vartheta(C_7)/7 * 1_7, 0) in TH(Gbar)`:**
  - Let `A_2` (distance 2 in `C_7`) and `A_3` (distance 3 in `C_7`) be the two edge orbits of `Cbar_7`, with `s_2 = rho - 1 > 0` and `s_3 = 2*rho - rho^2 > 0`.
  - `Z_G* = blockdiag(I_7 + s_2*A_2 + s_3*A_3, 1)` has diagonal `1_8`, exact zeros on all non-edges of `G`, and `Z_G* - outer(sqrt(b*), sqrt(b*))` has exact `Z[rho]` spectrum `{0^5, (4 - 3*rho + rho^2)^2, 1^1}` (`4 - 3*rho + rho^2 = 7/(2+rho) = 1.841166396302952 > 0`).
  - Therefore `vartheta(G, b*) <= 1`, certifying `b* in TH(Gbar)` without solver dependence.

## 3. Three Violations Refuting `POD1C`'s Theta-Default Global Extension

Under the theta-default global extension (`C(C_7) = conv_down(TH(Cbar_7) union {c*1_7})`, `C(Cbar_7) = TH(C_7) cap {sum b <= 1/c}`, `C(H) = TH(Hbar)` for other graphs including `G = Cbar_7 sqcup K_1`):

1. **Kronecker validity failure on `C_7 boxtimes G`:** Pairing `a = c*1_7 in C(C_7)` with `b* = (vartheta(C_7)/7 * 1_7, 0) in TH(Gbar)` on `Delta = {(i,i) : i=0..6}` yields exact weight `7 * c * (vartheta(C_7)/7) = c * vartheta(C_7) = 1.0180261825888783 > 1` (excess `+0.0180261825888783`). Note `b*` itself satisfies `max_{I in I(G)} sum_{v in I} b*_v = 2*vartheta(C_7)/7 = 0.9479049164 < 1`.
2. **Co-homomorphism contravariance failure on `iota: Cbar_7 -> G`:** Pulling back `b* in C(G) = TH(Gbar)` gives `iota*(b*) = (vartheta(C_7)/7)*1_7`, whose coordinate sum is `vartheta(C_7) = 3.3176672074 > 1/c = 3.2589212971` (excess `+0.0587459103`), violating `C(Cbar_7)`'s sum cut.
3. **Vrana additivity failure:** `vartheta(G) = vartheta(Cbar_7) + 1 = 3.1099162642 < 7c + 1 = 3.14795 = phi(Cbar_7) + phi(K_1)` (deficit `0.0380337358`).

**Control (why the non-uniform extreme vector matters):** The uniform vector `b_unif = (1/vartheta(G))*1_8 in TH(Gbar)` gives only `0.6906777603 <= 1` on `Delta`; the violation uses `b* in TH(C_7) x {0} subset TH(Gbar)`.

**Connected 8-vertex extensions:** For all `2^7 = 128` single-vertex extensions `H` of `Cbar_7` (127 connected, non-disjoint-union), zero-extending `b*` with `b_7 = 0` gives `vartheta(H, b*) = vartheta(Cbar_7, (vartheta(C_7)/7)*1_7) = 1.0` identically (checked explicitly via CLARABEL on pendant `H` at `v_0` where `vartheta(H) = 3.0000000007`, and complete join `Cbar_7 + K_1`).

## 4. Dual-Solver SDP Receipts (CLARABEL vs SCS)

Overall CLARABEL receipt: `solver="CLARABEL"`, `status="optimal"`, `min_dual_eig=-6.409e-11` (`>= -1e-9`), `max_eq_residual=2.887e-15` (`<= 1e-8`), `duality_gap=4.371e-11` (`<= 1e-7`).

| Graph | `vartheta` (CLARABEL primal) | `vartheta` (SCS primal) | `\|diff\|` | `min_dual_eig` (CLARABEL) | `duality_gap` (CLARABEL) |
|---|---|---|---|---|---|
| `C_7` | `3.317667207389` | `3.317667207395` | `6.203e-12` | `-4.503e-11` | `3.541e-11` |
| `Cbar_7` | `2.109916264202` | `2.109916264175` | `2.692e-11` | `-4.876e-12` | `7.231e-12` |
| `Cbar_7 sqcup K_1` | `3.109916264139` | `3.109916264175` | `3.574e-11` | `-6.409e-11` | `3.117e-11` |
| `C_7 + K_1` | `3.317667207384` | `3.317667207395` | `1.117e-11` | `-4.854e-11` | `4.371e-11` |

`b* in TH(Gbar)` check: CLARABEL `vartheta(G, b*) = 1.000000000008` (`min_dual_eig=-8.862e-12`, `eq_res=1.776e-15`, `gap=2.938e-11`); SCS `1.000000000000` (`min_dual_eig=-5.773e-14`).

## 5. Status Separation

- **Proved (exact arithmetic in `Q(rho)` / `Z[rho]` & exhaustive enumeration):** Graph invariants, `alpha(Cbar_7 sqcup K_1)=3`, `alpha(C_7 boxtimes G)=10`, co-homomorphism checks, `vartheta` minimal polynomials, rational bracket & sign proof that `c * vartheta(C_7) > 1.01802611895 > 1` (and for all `c > 1/vartheta(C_7)`), and closed-form `Z[rho]` primal matrix `Z_G*` proving `b* in TH(Gbar)`.
- **Numerical (dual-solver SDPs, CLARABEL + SCS):** Confirmation of `vartheta` values (agreement `<= 3.57e-11`), `vartheta(G, b*) = 1.0` (`<= 8.2e-12`), and pendant/join 8-vertex checks.
- **Refuted / killed:** Theta-default global extension of `POD1C-FINITE-POSET-ANSATZ` (`c=0.30685`, and any `c in (1/vartheta(C_7), 1/3]`).
- **Honest scope caveat:** A disjoint-union-closed extension `C(G1 sqcup G2) = conv(C(G1)x{0} union {0}xC(G2))` propagates the sum cut onto `Cbar_7 sqcup K_1` itself, so refuting *every* conceivable global rule requires also ruling out hereditary sum-cut propagation across connected induced supergraphs `H >= Cbar_7` (e.g., all 127 connected 8-vertex extensions left at `TH(Hbar)` fail identically). No global `C(G)` rule has been constructed for `POD1C`.
