# Move 93 — Non-Relaxation Wiles Contradiction: Möbius–Galois Algebra, $\Delta(\mathbb{Z}_7)$ Threshold, $K(u_2)\!\leftrightarrow\!K(u_1)$ & Ghosts Through $C_7^8$, and Exhaustive $C_5^4$ Rigidity

**Verdict:** `OVERALL: PASS 5/5` (`AST = 23,637 nodes / 0 viol`, **ZERO** convex relaxations, **ZERO** solvers, **ZERO** product-matrix operations, `wick` 32c CPU `19.771s`, `WICK_CLEAN`). Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

Full proofs, prior-art attribution, exact tables, and kill ledger: [`PROOF_NOTE_M93.md`](PROOF_NOTE_M93.md).

## Headline Results

1. **Exact Möbius–Galois & Sturm Real-Rootedness (`Thm 93-1a`):** $(1+2z)^3 P_u(-z/(1+2z)) = Z(C_7, z)$ (+ $C_5$ analogue); exact `Fraction` Sturm chains prove `5/5` and `10/10` strictly real negative roots for $Z(C_5^2, z)$ and $Z(C_7^2, z)$ despite an explicit $K_{1,4}$ claw.
2. **Exact 1D $\Delta(\mathbb{Z}_7)$ Threshold (`Thm 93-1b`):** $\max\{\,|\widehat{q}(1)| : q \in \Delta(\mathbb{Z}_7),\, \widehat{q}(2)=0\,\} = \tau_7 = \lambda_1^{(2)}/\lambda_0^{(2)} = 0.692021471630$ (unique 7 shifts of $q^*$), exact linear lower envelope $\Phi_7(a) = (a-\tau_7)/(1-\tau_7)$; $\tau_5 = 1/\varphi = 0.618033988750$.
3. **Ramified/Inert Ranks, $\mathbb{Z}[u]$ Norms & Kill Ledger (`Thm 93-1c`):** $\operatorname{rank}_{\mathbb{F}_7}(K(3)) = 5$ and $\operatorname{rank}_{\mathbb{F}_8}(K(\alpha)) = 5$ (**not** invertible); exact kill numbers for magnetic inertia (`5.8677`), Alon–Tarsi (`3.5`), and raw product formula (`2.6039^d`).
4. **$C_5^4$ Linear Census & $C_5^6$ `min_dual = 3` (`Thm 93-1d`):** `108/108` linear 2-dim ISs in $C_5^4$ (out of `[4,2]_5 = 806`) have `min_dual_sz = 2`; $C_5^6$ linear 125-IS $M=[[2,3,0],[0,2,4],[3,2,3]]$ has `0` conflicts (`7,750` pairs), `min_dual_sz = 3`, `1`-vertex rigid, `0` 2-vertex adj swaps.
5. **$C_7^1..C_7^8$ Dual-Domain Galois Engine (`Thm 93-2a`, `5.76M` in `0.174s`):** Global max nonzero Fourier mode lives inside `neg_u2` with `k_3 = 1` for **all `8/8` dims**; `k_3 = 1` holds `77.3%–100%` of `neg_u2` (`avg k_3 = 1.00 → 1.51`, `O(1)`); `2\xi` Galois-2 doubles carry `46.3%–64.0%` of `K(u_1)` deficit; `max|F|/M` crosses $\tau_7$ at `d=4,5,6,8` (`0.6079` at `d=8`); `g7 → 0.1411` (`1/7`), `g8 → 0.1063` (`1/8`), `j56 → 0.0112` (`1/56`), `holes = 0` (`C_5` controls: `100%` ghosts).
6. **100% Zero-Truncation Exhaustive $C_5^4$ Rigidity (`Thm 93-2b`, `19.02s`):** Across ALL `671,138` slice-0 5-ISs (`14,224` canonical orbits, `trunc = 0`), **`p1_nonfib_sols = 0`** (slice-fibered rigidity **proved**), **but** `2,330` switched 25-ISs break all 624 nonzero mod-5 characters reaching exact **`max|F| = 15.0`** (`|F|^2/M^2 = 0.3600 < 0.3696` of $C_7^8$!) — **refuting** `max|F|^2/M^2 == 1.0` rigidity while preserving $v_1 \equiv 1$ everywhere (`100%` ghosts).

## Artifacts & Reproduction

- [`m93a_exact_mobius_galois_threshold_and_c5_rigidity.py`](m93a_exact_mobius_galois_threshold_and_c5_rigidity.py) → [`m93a_out.json`](m93a_out.json)
- [`m93b_wick_galois_coupling_ghosts_c7n8_and_exhaustive_c5_4.py`](m93b_wick_galois_coupling_ghosts_c7n8_and_exhaustive_c5_4.py) → [`m93b_out.json`](m93b_out.json)
- [`checks/verify_move93.py`](checks/verify_move93.py) (`OVERALL: PASS 5/5`)
