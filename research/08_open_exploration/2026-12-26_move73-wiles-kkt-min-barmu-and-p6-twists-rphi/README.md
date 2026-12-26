# Move 73 — Wiles KKT Floor & Pure-IS Domination (`73-A`) | New All-Time Low $R_\varphi/n$ on $\mathcal{P}_6$ Twist `T*` (`73-B`)

**Date:** 2026-12-26 · **Status:** **CLOSED (`23/23 PASS`, `OVERALL: PASS`, `AST = 14,986` nodes / `0` violations, `WICK_CLEAN`)**  
**Ground-Truth Corridor (unchanged):** `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
**Full Proof Note:** [`PROOF_NOTE_M73.md`](PROOF_NOTE_M73.md) · **Independent Verifier:** [`checks/verify_move73.py`](checks/verify_move73.py).

## Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- **100% Wiles proof-by-contradiction focus (zero side-detours):** Attacks exact `min-bar_mu` KKT impossibility (`Thm 73-1`) rather than linear shift tests (which flip past `1.0` on $I_{367}@0.580$ even with `30.07%` holes).
- **Breaks the $H^\perp$-product lower-envelope conjecture for $R_\varphi / n$ (Seam `S1` / Bucket 45):** Discovers that `42/48` Move-54 `wt3=6` non-product twists on $\mathcal{P}_6$ (`b0 = 1.04e-16` exact) strictly beat $(H^\perp)^2$.

## Key Results

1. **NEW ALL-TIME LOW $R_\varphi / n$ ON $\mathcal{P}_6$ (`73-B2`, [`m73b_rphi_p5_dip_and_p6_twists.py`](m73b_rphi_p5_dip_and_p6_twists.py), `wick` 32c `5497.92 s`):**
   - Explicit rational twist **`T* = {H_0=[1,0,0,0,2,3], H_1=[0,1,2,3,0,3]}`** (`2,401`v, `bad_b0=0`):
     - `ord=[2,5,0,1,3,4]`: **`R_phi = 0.296847404` (`0.049474567/coord`, `-2.67%` below $H^\perp/3 = 0.050830221$)**.
     - `ord=[2,1,5,4,0,3]`: **`R_2 = 0.055173484` (`0.009195581/coord`, `-66.05%` vs $(H^\perp)^2$)** while `R_phi = 0.335140297`.
   - Deep $\mathcal{P}_5$ (`73-B1`, `800` iters, `b0 <= 7.43e-12`): `R_2` pushed to `0.391826155` (`-0.000894` vs additive) while `R_phi` rose `+0.003504` to `0.587679689`; `R_phi` locked exact at `0.584176014`. `any_rphi_le_0 = False`.
2. **Pure-IS Domination & Wiles KKT Hunt (`73-A`, [`m73a_wiles_kkt_min_barmu.py`](m73a_wiles_kkt_min_barmu.py), `wick` 32c `15.78 s`):**
   - `C_5^2, C_5^4` exact `D*=1.0, holes=0, bar_mu=0`; `grad_J FD <= 1.37e-8`.
   - **`73-A1` (`s_0^{IS}`):** `C_7^2: 1.0`, **`C_7^3: 0.754878` ($s^2+s^3=1$!)**, `C_7^4: 1.0`, `C_7^5: 1.0` (`s_0=0.580`: `57.1%/49.0%/52.1%/30.4%` holes; `C_7^5 D*=0.30828`).
   - **`73-A2` (`min-bar_mu` KKT):** `0` low-$\bar{\mu}$ KKT points below `0.618034` (`C_7^3: H^⊥ 0.2807`, `C_7^4: H^⊥×p_1^* 0.2686`, `C_7^5@0.580: 0.2669`, vs `C_7^5@0.650: 0.0321`).
