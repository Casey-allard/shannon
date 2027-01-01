# Move 122 — Cross-Cycle Obstruction Scaling (`C_5, C_7, C_9, C_{11}, C_{13}`) & Circular-Clique Sandwich (`C_5 ≤ E_{11/4} ≤ C_7 ≤ E_{11/3} ≤ C_{11}`)

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Both cross-cycle tracks requested by user: (1) Cross-cycle obstruction scaling across `C_5, C_7, C_9, C_{11}, C_{13}` (`C_7` and `C_{11}` primary, `C_5` strictly control) — Galois umbrellas, Galois Non-Tiling, `d = 2` potential residuals, cyclic-residue packing rates; (2) 8-graph circular-clique sandwich `E_{11/5} ≤ E_{7/3} ≤ C_5 ≤ E_{11/4} ≤ C_7 ≤ E_{11/3} ≤ C_9 ≤ C_{11}`, co-homomorphisms, and mixed strong products |
| Builds on | [`move121`](../2027-01-01_move121-c5-nonlinear-var-zero-conservation/README.md), [`move83`](../2026-12-26_move83-wiles-m82ceil-copositive-kkt-1rescue-c7n10-and-3shell-eb2-c7n8/PROOF_NOTE_M83.md), [`move119`](../2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/README.md) |
| Assumption it breaks | Breaks the $C_5$-only isolation of Moves 120–121 by testing **all** odd cycles up to $C_{13}$ (and Galois theorems up to $p = 201$) plus the tight 11-vertex circular-clique bracket around $C_7$. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 122 key results ([`REPORT_M122_C5_C7_C11.md`](REPORT_M122_C5_C7_C11.md)):**
  - **Theorem 122.1 (`proved (written)`):** Closed-form rank-3 primal umbrella $\sigma_j(U_p)$, exact PSD count $\lfloor(p+1)/4\rfloor$ for odd primes (`C_5: 1, C_7: 2, C_{11}: 3, C_{13}: 3`; composite **`C_9: 1`**!), universal rank-1 intertwining $\sigma_j(U_p)\sigma_{j'}(U_p) = \frac{\vartheta_j\vartheta_{j'}}{p}J$, and $C_{11}$'s strictly PD triple Hadamard `H_135` (`max_eig = 1.419132 < 2.042217 = vt(C_11bar)`).
  - **Theorem 122.2 (`proved (written)`):** Exact Galois Non-Tiling criterion ($\exists$ odd $j \in (p/3, p/2)$ coprime to $p \implies u_j > 1 \implies \{\psi^{(p)}=1\} = S$ for all $n \ge 1$). Verified for all odd $p \in [5, 201]$: **only `[5, 9, 21]` fail**; every odd prime $p \ge 7$ (including `C_7, C_{11}, C_{13}`) passes!
  - **`p ≡ 3 (mod 4)` potential-residual spike (`Part 1C`):** `D_KL/d` and `H2_pot` spike **`2×–3×`** higher on `C_7` (`0.012064 / 0.021455`) and `C_{11}` (`0.007441 / 0.013578`) than on `C_9` (`0.004188`) and `C_{13}` (`0.003788`), with `C_5 = 0` and **`C_7` as the global peak**!
  - **Sandwich & `E_{11/3}` surprise (`Parts 2A–2C`):** All 8 circular cliques satisfy $\vartheta' = \vartheta$ and $\vartheta'_2{}^{1/2} = \vartheta$. `C_11bar -> (C_5 u C_7)bar` is `INFEASIBLE`; exact mixed products `C_7×E_{11/4}=7`, `C_7×E_{11/3}=10`, `C_5^2×E_{11/4}=11`, `C_5^2×E_{11/3}=16` (`C_5^2×C_{11} in [25, 26]`). Crucially, `E_{11/3}` (`vt=3.4518 > vt(C_7)`) hits $\alpha_2 = 11$ and $M_4 = 121$ (`sqrt(11) = 3.3166 < vt(C_7)`) with a *nearly flat* `d = 2` dual potential (`v1 in [0.8495, 1.0000]`, **`14×` smaller `D_KL/d = 0.000865`** than `C_7`!).
- **Next single theorem-first step (`Move 123`):** Test whether `E_{11/3}`'s flat `d = 2` potential breaks down at `d = 3` (`|S| = 33`), AND derive the **first upper-bound inequality using Theorem 122.2's middle Galois conjugate ($u_j > 1$)** simultaneously across **`C_7`, `C_{11}`, and `C_{13}`** (explaining why `C_7, C_{11}` spike `2×–3×` above `C_9, C_{13}`)!

### Independent question

Why does the `p ≡ 3 (mod 4)` pair (`C_7, C_{11}`) carry `2×–3×` larger normalized Lovász-potential divergence $D_{\mathrm{KL}}(q_1 \| U)/d$ and `H_2^{\mathrm{pot}}` than `C_9, C_{13}` (while `E_{11/3}` stays `14×` flatter at `d = 2`), and does that middle-Galois-conjugate ($u_j > 1$) cancellation translate to an all-$n$ lower bound on $D_{\mathrm{KL}}(q_1 \| U)/n$ for every odd prime $p \equiv 3 \pmod 4$?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M122_C5_C7_C11.md` | Written proofs of Theorems 122.1–122.2, all Track 1 & Track 2 tables, synthesis | yes |
| `checks/check_track1_odd_cycle_scaling.py` | Track 1 standalone verifier (`PASS`, `exit 0` under `-W error`, `2.86s`) | yes |
| `checks/check_track2_c11_sandwich.py` | Track 2 standalone verifier (`Part 2A/2B` + fixed `Part 2C`, `exit 0` under `-W error`) | yes |

## Evidence

1. **Theorem 122.1 (`check_track1_odd_cycle_scaling.py` Part 1A, `PASS`):** Exact closed-form rank-3 umbrella verified on `C_5, C_7, C_9, C_{11}, C_{13}, C_{17}, C_{19}` (max intertwining err `<= 2.5e-12`; `PSD = 1, 2, 1, 3, 3, 4, 5`). On `C_{11}`, `H_35` (`max_eig=1.905304`) and strictly PD `H_135` (`min_eig=0.265548, max_eig=1.419132`) lie below `vt(C_11bar) = 2.042217`.
2. **Theorem 122.2 (`Part 1B`, `PASS`):** Across all odd $p \in [5, 201]$, only `[5, 9, 21]` fail $\exists$ odd $j \in (p/3, p/2)$ coprime to $p$; every odd prime $p \ge 7$ obeys all-$n$ Galois Non-Tiling (`C_7: u_3=2.2470`, `C_{11}: u_5=3.5133`, `C_{13}: u_5=1.4100`).
3. **Cross-cycle `d = 2` residuals & cyclic-residue packing (`Parts 1C–1D`, `PASS`):** `D_KL/d` (`C_5: 0.000000`, `C_7: 0.012064`, `C_9: 0.004188`, `C_{11}: 0.007441`, `C_{13}: 0.003788`); middle umbrella $\rho_j / \lambda_{\max}$ drops `0.267` (`C_7`) $\to$ `0.145` (`C_{11}`).
4. **8-graph sandwich census & mixed products (`check_track2_c11_sandwich.py` Parts 2A–2B, `PASS`):** $\vartheta' = \vartheta$ and $\vartheta'_2{}^{1/2} = \vartheta$ across all 8 graphs; `C_11bar -> (C_5 u C_7)bar` `INFEASIBLE`; `E_{11/4}bar -> C_7bar`, `C_7bar -> E_{11/3}bar`, `C_5bar -> E_{11/4}bar` all verified `FEASIBLE` with explicit maps; `E_{11/3}` hits `a2=11, M4=121`; `E_{11/4}` hits `M4=27 (2.2795 > sqrt(5))`.
5. **Fixed dual Lovász potentials (`Part 2C`, `PASS`):** Corrected `dual_lovasz_circulant` to maximize $\lambda_0 = p/\vartheta(G)$ (asserting exact match with $\vartheta(G)$); verified `E_{11/4}` (`D_KL/d=0.008729`), `C_7` (`0.012064`), `E_{11/3}` (`0.000865`, `v1 in [0.8495, 1.0000]`), and `C_{11}` (`0.007441`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M122.1` (Theorem 122.1: Rank-3 Umbrella, PSD Count, Rank-1 Intertwining & `C_{11}` `H_135`)** | `proved (written)` | `REPORT_M122_C5_C7_C11.md` §1 | `check_track1_odd_cycle_scaling.py` Part 1A | `C_5, C_7, C_9, C_{11}, C_{13}, C_{17}, C_{19}` |
| **`M122.2` (Theorem 122.2: All-$n$ Galois Non-Tiling for Every Odd Prime $p \ge 7$)** | `proved (written)` | `REPORT_M122_C5_C7_C11.md` §2 | `check_track1_odd_cycle_scaling.py` Part 1B | All odd $p \in [5, 201]$ (fails: `[5, 9, 21]`) |
| **`M122.3` (`p ≡ 3 (mod 4)` `d = 2` Potential-Residual Spike: `C_7, C_{11}` > `C_9, C_{13}`)** | `computer-assisted (exact arithmetic)` | `REPORT_M122_C5_C7_C11.md` §3.1 | `check_track1_odd_cycle_scaling.py` Part 1C | `C_5` (`0.000000`) vs `C_7..C_{13}` |
| **`M122.4` (8-Graph Sandwich, `C_11bar ↛ (C_5 u C_7)bar`, Mixed Products & Flat `E_{11/3}`)** | `computer-assisted (exact arithmetic)` | `REPORT_M122_C5_C7_C11.md` §4 | `check_track2_c11_sandwich.py` | All 8 $E_{p/q}$ graphs, `C_7/C_5/C_5^2` products |

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move122-odd-cycles-c5-c7-c11-obstruction-sandwich/checks/check_track1_odd_cycle_scaling.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move122-odd-cycles-c5-c7-c11-obstruction-sandwich/checks/check_track2_c11_sandwich.py
```

## Closing summary

*(Active — awaiting Move 123 `d = 3` `E_{11/3}` potential check and middle-Galois-conjugate lower bound on $D_{\mathrm{KL}}(q_1 \| U)/n$ across `C_7, C_{11}, C_{13}`.)*
