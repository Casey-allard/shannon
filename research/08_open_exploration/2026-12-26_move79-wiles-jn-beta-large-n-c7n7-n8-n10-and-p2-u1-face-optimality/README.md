# Move 79 — Large-$n$ Wiles Fekete $J_n(\beta; 0.580)$ (`C_7^7, C_7^8, C_7^{10}`) (`Thm 79-1`) & Exact $B_1$-Shell / Chiral `P_2^*` / `C_7^6` $\mathcal{P}_6$ Floor (`Thm 79-2`)

**Phase:** `08_open_exploration` · **Date:** `2026-12-26` · **Status:** `closed` (**`PASS 5/5`**, `AST = 24,336 nodes / 0 viol`, `wick` 32c CPU, `WICK_CLEAN`) · **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$)

**Question:** Does $J_n(\beta; 0.580)$ remain strictly bounded away from `0` across `C_7^7` (`N=823,543`), `C_7^8` (`I_12143`, `N=5,764,801`), and `C_7^{10}` (`I_134705` sparse hole-relaxation, `N=282,475,249`), and does the rigid chiral 21-vertex `P_2^*` remain optimal on the $u_1$-face $\mathcal{P}_n$ through `C_7^6` (`N=117,649`)?

**Broken Assumptions:**
- Breaks **Move 78's $n \le 6$ finite horizon** via an exact $O(n)$ fused product-rule stencil (`C_7^7, C_7^8`) and exact half-split bucket CSR Hamming-distance engine (`C_7^{10}`, `|S_{10}| = 159,705`, `826,764` edges) (`Thm 79-1`).
- Breaks **Move 78's ALM-only $n \le 5$ $\mathcal{P}_n$ audit** via exact $B_1$-shell energy identity (`3.12e-17..5.55e-16`), complete 19-vertex $\mathcal{P}_2^{D_4}(C_7)$ enumeration, 200-start unrestricted 24D $\mathcal{P}_2$ proving spontaneous chiral $C_2$ symmetry breaking, 50-start $\mathcal{P}_3$, and `C_7^6` $\mathcal{P}_6$ (`Thm 79-2`).

## Key Verified Results

Full derivations and complete tables live in [`PROOF_NOTE_M79.md`](PROOF_NOTE_M79.md).

- **`Thm 79-1` (`PASS`, sparse-vs-dense `<= 1.78e-14`, `C_5^4` `weak_holes = 0, J = 0`):**
  - **Hole decay:** `hole(1/φ)` drops `15.10% (n=7) → 9.58% (n=8) → 2.78% (n=10)`; `hole(0.580)` drops `52.85% → 48.07% → 32.31%`.
  - **No large-$n$ collapse at $\beta \ge 25$:** `C_7^7` `J = [0.1828, 0.1953, 0.2022]`; **`C_7^8` (`5.76M`) `J = [0.1800, 0.1883, 0.1958]`** (locked onto `p_2^{*\otimes 4}`); **`C_7^{10}` (`S_{10}`) `J_supp = [0.4202, 0.8144, 1.5984]`** (`mass_H <= 5.7%`, `eps >= 0.01566`).
- **`Thm 79-2` (`PASS`, `b1_err = 3.12e-17..5.55e-16`, `C_5^4 mu^P = 0`):**
  - **Exact chiral symmetry breaking:** 19-vertex $\mathcal{P}_2^{D_4}(C_7)$ bottoms at `P_1^{*\otimes 2}` (`0.234113 / 0.242120`), whereas unrestricted 24D $\mathcal{P}_2$ locks onto the rigid **21-vertex chiral `P_2^*`** (`0.19403411 / 0.20313172`, `E_{B_1} = 0.33201344`, `-17.1%` vs $D_4$, containing all 10 vertices of `I_10` plus 11 bridges, `proj_kkt = 7.06e-15`).
  - **`C_7^6` (`N = 117,649`, 6 seeds):** snaps right back onto **`P_2^{*\otimes 3}`** (`supp = 9,261 = 21^3`, `0.202825 / 0.193749`, `eps = 3.41e-8`).

## Files

- [`m79a_jn_beta_c7n7_c7n8_and_c7n10_sparse.py`](m79a_jn_beta_c7n7_c7n8_and_c7n10_sparse.py) (`AST: 12,005 / 0`) → [`m79a_out.json`](m79a_out.json) (`27 KB`)
- [`m79b_u1_face_exact_b1_polytope_p2_and_c7n6.py`](m79b_u1_face_exact_b1_polytope_p2_and_c7n6.py) (`AST: 8,671 / 0`) → [`m79b_out.json`](m79b_out.json) (`48 KB`)
- [`checks/verify_move79.py`](checks/verify_move79.py) (`AST: 3,660 / 0`) — independent zero-shared-code verifier (**`OVERALL: PASS 5/5`**)
- [`PROOF_NOTE_M79.md`](PROOF_NOTE_M79.md)
