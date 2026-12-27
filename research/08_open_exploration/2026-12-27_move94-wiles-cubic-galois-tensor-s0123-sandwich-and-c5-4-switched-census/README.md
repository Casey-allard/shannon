# Move 94 — Cubic Galois 3-Tensor $N_{\mathrm{tr}}(I)$, Pairwise `S_{01}/S_{02}/S_{03}` $\tau_7$-Sandwich, $C_7^{1..8}$ Bispectrum & Energy, and Exhaustive 2,330-Code $C_5^4$ Census

**Verdict:** `OVERALL: PASS 5/5` (`AST = 16,905 nodes / 0 viol`, **ZERO** convex relaxations, **ZERO** solvers, **ZERO** product-matrix operations, `wick` 32c CPU `20.280s`, `WICK_M94_CLEAN`). Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

Full proofs, prior-art attribution, exact tables, and kill ledger: [`PROOF_NOTE_M94.md`](PROOF_NOTE_M94.md).

## Headline Results

1. **Exact Cubic Galois 3-Tensor & $C_5$ Contrast (`Thm 94-1a`):** All $343$ triples of $\overline{T}_{\mathrm{Gal}}$ lie in `{-1: 49, 1/3: 42, -1/3: 42, 0: 210}`; exact global $T_1^{\otimes d}$ matches `N_tr = (15, 62, 699)` with `0` residual in $\mathbb{Q}(s)$ (while factored $\overline{T}_{\mathrm{Gal}}^{\otimes d}$ diverges at $d=3$: `593/9 != 699`); on $C_5$, $T_{\mathrm{Gal}}^{(5)} = -J_5$ identically.
2. **Pairwise `S_{01}/S_{02}/S_{03}` $\tau_7$-Sandwich & 4-Term $\sum_x W_I$ (`Thm 94-1b`):** Zero-float $\mathbb{Q}(s)$ proofs that $K(u_1)K(u_2)$, $K(u_1)K(u_3)$, $-K(u_2)K(u_3)$ live strictly on $S_{01}, S_{02}, S_{03}$; `-K(u_2)K(u_3)` is PSD, distance-3 zero, ratio `== u_2`; exact 4-term $\sum_x W_I = (0, 17, 552)$ (`0` err).
3. **Kill Ledger & $C_5^6$ Calibration (`Thm 94-1c`):** Non-circulant Hermitian inertia on $C_7$ hits `5.0688` (matching `4.0`); tensor-power `avg k_3/d` is `0.404` (`I_3^3`) / `0.500` (`I_{10}^2`); $C_5^6$ `M=[[2,3,0],[0,2,4],[3,2,3]]` satisfies `v_1 = v_2 = 1` (`err <= 4.4e-16`), `124/124` duals in `S_{2col}`, `0` chiral bispectrum.
4. **$C_7^{1..8}$ Cubic Galois & Additive Energy Census (`5.76M` in `0.275s`):** `N_tr/dc: 3.89 → 201.95` (`1.94^d`), `B0_cubic` oscillates `[-10.6%, +9.5%]`, `W+` climbs `0.500 → 0.756 (0.716 @ d=8)`, `r12: 0.939 → 0.837` (hugs `rho`), `E/M^2: 2.11 → 258.06` (`BSG = 0.591 @ d=8`, `10.1×` random).
5. **Exhaustive 2,330-Code Switched $C_5^4$ Census (`19.24s`, `trunc = 0`):** **`2,330/2,330`** satisfy `v_1 == 1`, `v_2 == 1`, and `100%` `S_{2col}`; `max|F|` takes only 3 values `{'15.0000': 64, '20.0000': 1946, '22.0636': 320}`; `E_add in [2809, 4625]`; **AND `2,180/2,330` (`93.6%`) have `|I-I| != |I+I|` and nonzero chiral bispectrum up to `0.143627` (`5.1×` $C_7^4$'s `0.02807`!)** — permanently killing bispectrum chirality and `|I-I| != |I+I|` as $C_5$-vs-$C_7$ separators.

## Artifacts & Reproduction

- [`m94a_exact_cubic_galois_tensor_s0123_and_kills.py`](m94a_exact_cubic_galois_tensor_s0123_and_kills.py) → [`m94a_out.json`](m94a_out.json)
- [`m94b_wick_cubic_galois_c7n8_and_c5_4_2330_census.py`](m94b_wick_cubic_galois_c7n8_and_c5_4_2330_census.py) → [`m94b_out.json`](m94b_out.json)
- [`checks/verify_move94.py`](checks/verify_move94.py) (`OVERALL: PASS 5/5`)
