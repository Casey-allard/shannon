# Generation 26 Independent Zero-Shared-Code Audit Report

**Target:** `/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/`  
**Verifier Script:** [`verify_gen26.py`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/audit/verify_gen26.py) (100% zero-shared-code; ZERO imports from `track1_priv_chain/` or `track2_aniso_and_13_8/`)  
**Audit Output JSON:** [`audit_gen26_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/audit/audit_gen26_out.json)  
**Environment:** CPU-only (`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=8`, ZERO GPU, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR` on NVMe scratch)  
**Total Audit Runtime:** `598.37s`  
**Overall Verdict:** **PASS** (with 4 minor non-mathematical prose/rounding notes and 1 serialization note documented in Section 4)

---

## Executive Summary

| Audit Pillar | Sub-Check | Independent Verification Result | Status |
| :--- | :--- | :--- | :---: |
| **Pillar 1 (`track1_priv_chain/`)** | **1.1** `(15, 4)` `(2, 3)` Exact Saturation | `rank = 4`, `AF = ZF = True`, `|E_U| = 6,266`, `K = 3,133`, `min(w) = 2.059e-10 > 0`, **exact integer zero-coset proof**: `0 / (3,133 × 2,401)` violations (`max|Psi_0| == 0.0` exact), brute-force `6,266`-edge `max|avg_cos + 1| = 3.397e-14`, `|1 + S - Psi_0| = 7.105e-15`. | **PASS** |
| **Pillar 1 (`track1_priv_chain/`)** | **1.2** `(15, 4)` `(2, 6)` & `(3, 6)` Interior Contraction | `rank = 4`, `AF = ZF = True`, `|E_U| = 6,234`; exact DP `|Z| = 10,767,852` (`(2,6)`) and `10,769,624` (`(3,6)`); all JSON Shifted-Constant scalar identities exact; **independently synthesized dual witnesses verified across ALL `10.77M` zero cosets**: `(2,6)` `margin = +0.07533 > 0` (`kappa = 0.999999999747 < 1`), `(3,6)` `margin = +0.12276 > 0` (`kappa = 0.999999999650 < 1`). | **PASS** |
| **Pillar 1 (`track1_priv_chain/`)** | **1.3** Multi-Private `r = 4` Ladder (`n = 13, 14`) | All `14/14` `(13, 4)` and `47/47` `(14, 4)` JSON scalar formulas exact (`0` errors); `2` spot-checked `(13, 4)` orbits (`|Z| = 0, 324`) and `3` spot-checked `(14, 4)` orbits (`|Z| = 2,214, 24,716, 55,512`) independently reconstructed (`rank = 4`, `ZF = True`, exact `|E_U|`, exact `|Z|`) and independently certified to strictly contract. | **PASS** |
| **Pillar 1 (`track1_priv_chain/`)** | **1.4** Probe G26-1A (`H_{8,2}^*` `S(0)`, Star DP, Schur LP) | `S(0) = {0}` on `col 0..5` and `{0, 3, 4}` on `col 6, 7`; exact `36 / 16,807` empty-set absorbing state count; `k = 1..8` big-int star DP exact single-integer match (`col 2`: `k=2 -> 10,085,598`, `k=3 -> 214,266,042,612`; `col 3`: `k=2 -> 10,089,310`, `k=3 -> 214,272,167,404`); independent Schur LP exact match to `< 1e-9` on `col 0, 2, 3, 6`. | **PASS** |
| **Pillar 2 (`track2_aniso_and_13_8/`)** | **2.1** Zero-FFT Poisson-Gradient & 1st-Order LP | Closed-form gradient vs 4th-order central finite differences (`h = 1e-3`): `U_1 (7,2)` `err0 = 9.83e-13`, `errZ = 1.91e-14`, `LP = 0.49160244 > 0`; `H_{8,2}^* (8,2)` `err0 = 2.21e-12`, `errZ = 2.58e-14`, `LP = 0.0`. | **PASS** |
| **Pillar 2 (`track2_aniso_and_13_8/`)** | **2.2** True AF `d_dual >= 5, 6` Benchmark & `H_cyc` | Exact `AF = True` (`B_{alpha_1} == 3.3176672074`), `d_dual = 6`, exact `|E_U|`, exact `|Z|`; full global `7^{n-r}` FFT certification: `AF_12_4_d6` `CoordAniso = 3.274631 < TH7` (report `3.276631`), `AF_13_4_d6` `CoordAniso = 3.304697 < TH7` (report `3.305556`), `AF_11_3_d6` `LP_coord = 0.0`, `LP_pair = 31.0448`, `PairAniso = 3.317505 < TH7` (report `3.317535`); cyclic `H_cyc` `d_dual = 6`, cyclic-invariant, `LP_coord = 0.0`. | **PASS** |
| **Pillar 2 (`track2_aniso_and_13_8/`)** | **2.3** `[13, 8]_7` Arithmetic-Diamond Pruning | Exhaustive GL-orbit check confirms exact lossless thresholds `|F_6| >= 6` (collinear `(v, 2v)` witness) and `|F_5| >= 20` (`(v, 2v, w)` witness); independent Python bit-exact check across `500` random depth-6 states + synthetic `|F_6| = 6` collinear & `|F_6| = 8` independent cases: **`0` discrepancies**. | **PASS** |
| **Pillar 3 (Hygiene)** | **3** Workspace & Read-Only Hygiene | `0` `__pycache__` dirs, `0` `.pyc`/`.pyo`/`.bin`/`.o`/`.so`/`.a`/`.out` files, `0` non-`.py` executables, `0` scratch leftovers, `0` modified tracked files in `/home/callard/shannon/`. | **PASS** |

---

## 1. Pillar 1 Detailed Findings (`track1_priv_chain/`)

1. **`H_{15,4}^{priv_glue}(2, 3)` Exact Saturation:**
   - Reconstructed `H` from `H_{8,2}^*` (`4 × 15` over $\mathbb{F}_7$) and verified `rank = 4`, `AF = ZF = True`, `|E_U| = 6,266`.
   - Unpacked `primal_witness_b85` from `probeG26_1B_out.json` (`K = 3,133` cosets, `min(w) = 2.059e-10 > 0`).
   - Verified in **exact integer arithmetic** across all `3,133 × 2,401 = 7,522,333` pairs $(\xi, h)$ that every dual codeword $h \in H$ hits $\{3, 4\} \pmod 7$ on $(\xi + h) \bmod 7$: `0` violations (`max|Psi_0| == 0.0` exact).
   - Brute-forced `cos(2pi/7 * (E_U @ Xi.T)) @ w` across all `6,266` edges: `max|avg_cos + 1| = 3.397e-14 < 1e-11`, `|1 + sum(w) - 7^11/TH7^15| = 7.105e-15`.

2. **`H_{15,4}^{priv_glue}(2, 6)` and `(3, 6)` Interior Contraction:**
   - Verified `rank = 4`, `AF = ZF = True`, `|E_U| = 6,234`, and exact DP zero-coset counts `10,767,852` (`(2, 6)`) and `10,769,624` (`(3, 6)`).
   - Verified all scalar identities of the Exact Shifted-Constant Interior Contraction Theorem (`margin = dpsi0 + S * min_Z > 0`, `psi_min_nz_lb = f_7(2)^{15}/7^4`, `eps_cert`, `theta_ub`, `kappa < 1`).
   - Because `probeG26_1B_out.json` did not serialize the dual weight vectors $\lambda_e$ for `(2, 6)` and `(3, 6)`, we independently synthesized dual perturbations via accelerated Nesterov PGD + active-set cutting planes and evaluated $\min_{z \in \mathcal{Z}(H)} \Delta\Psi(z)$ across **ALL `10,767,852` and `10,769,624` zero cosets** using a rank-factored bilinear scan:
     - `(2, 6)`: `dpsi0 = 2.0130`, `min_Z = -0.06580`, **`margin = +0.07533 > 0`**, `kappa = 0.999999999747 < 1` (even tighter than Track 1's `+0.05736`).
     - `(3, 6)`: `dpsi0 = 2.7113`, `min_Z = -0.08790`, **`margin = +0.12276 > 0`**, `kappa = 0.999999999650 < 1` (even tighter than Track 1's `+0.08450`).

3. **Multi-Private `r = 4` Ladder (`n = 13, 14`):**
   - Verified all `14/14` `(13, 4)` and `47/47` `(14, 4)` scalar certification formulas (`0` errors).
   - Independently reconstructed `H`, verified `rank = 4`, `ZF = True`, exact `|E_U|`, exact `|Z(H)|` via independent block-factored alive-set enumeration, and independently synthesized & verified exact dual contraction certificates on:
     - `(13, 4)` orbit `3` (`|Z| = 0`, `|E_U| = 686`) and orbit `6` (`|Z| = 324`, `|E_U| = 666`).
     - `(14, 4)` orbits with `|Z| = 2,214`, `24,716`, and `55,512` (highest `|Z|` orbit).

4. **Probe G26-1A (`H_{8,2}^*` `S(0)`, Star DP, Schur LP):**
   - Confirmed `S(0) = {0}` on `col 0..5` and `{0, 3, 4}` on `col 6, 7`.
   - Confirmed exact `36 / 16,807` empty-set absorbing state count on `col 2` and `col 3`.
   - Confirmed exact single-integer match for all `k = 1..8` star DP counts (`col 2`: `k=1: 2,280`, `k=2: 10,085,598`, `k=3: 214,266,042,612`; `col 3`: `k=2: 10,089,310`, `k=3: 214,272,167,404`).
   - Independently solved the `68 × 2,280` Schur-product LP on `H_{8,2}^*` for `col 0, 2, 3, 6`, matching `probeG26_1A_out.json` (`0.153039, 0.365011, 0.341985, 0.000000`) to `< 1e-9`.

---

## 2. Pillar 2 Detailed Findings (`track2_aniso_and_13_8/`)

1. **Zero-FFT Poisson-Gradient Formula & 1st-Order LP:**
   - Independent closed-form gradient matched 4th-order central finite differences (`h = 1e-3`) to `9.83e-13` (at `0`) and `1.91e-14` (on `Z`) for `U_1 (7, 2)`, and `2.21e-12` (at `0`) and `2.58e-14` (on `Z`) for `H_{8,2}^* (8, 2)`.
   - Independent `linprog(..., method='highs')` reproduced `LP(U_1) = 0.49160244 > 0` and `LP(H_{8,2}^*) = 0.0` exactly.

2. **True Active-Free `d_dual >= 5, 6` Benchmark & `H_cyc`:**
   - Verified `AF = True` (`B_{alpha_1} == 3.3176672074` exact), `d_dual = 6`, exact `|E_U|`, and exact `|Z|` on `AF_12_4_d6`, `AF_13_4_d6`, `AF_11_3_d6`.
   - Independently optimized and globally certified via full `7^{n-r}`-point `k`-D FFT (`min_chi Psi(chi) >= 0` with exact $\eta$-shift):
     - `AF_12_4_d6` (`7^8` FFT): `CoordAniso = 3.274631 < TH7` (`min_psi = -2.22e-16`, beating report's `3.276631`).
     - `AF_13_4_d6` (`7^9` FFT): `CoordAniso = 3.304697 < TH7` (`min_psi = +4.44e-16`, beating report's `3.305556`).
     - `AF_11_3_d6` (`7^8` FFT): `LP_coord = 0.0`, `LP_pair = 31.0448`, `PairAniso = 3.317505 < TH7` (`min_psi = 0.0`, beating report's `3.317535`).
   - Reconstructed cyclic `H_cyc (15, 4)` from `(x^{15} - 1)/(x^4 + 2x^3 + 4x^2 + x + 2) mod 7`, verified `rank = 4`, `AF = True`, `d_dual = 6`, cyclic invariance, and `LP_coord == 0.0` via 15 cyclic shifts of a nonzero-gradient zero coset.

3. **`[13, 8]_7` Arithmetic-Diamond Pruning (`probeG26_2B_out.json`):**
   - Verified exact lossless thresholds in $\mathbb{F}_7^5$: `min|S_2| = 6` (achieved by collinear `(v, 2v)` with `S_2 = {±v, ±2v, ±3v}`) and `min|S_3| = 20` (exhaustive over all GL-reduced triples in $\mathbb{F}_7^3$, achieved by `(v, 2v, w)`).
   - Independent Python bit-exact comparison of `exists_8th_col(S_6)` vs `exists_diamond_in_F6(F_6)` across `500` random depth-6 states + synthetic `|F_6| = 6` collinear and `|F_6| = 8` independent cases: **`0` discrepancies**.

---

## 3. Pillar 3 Workspace & Read-Only Hygiene Audit

Verified via `verify_gen26.py`:
- `__pycache__` directories in `gen26_saturation_and_branch3/`: **`0`**
- `.pyc`/`.pyo`/`.bin`/`.o`/`.so`/`.a`/`.out` files in `gen26_saturation_and_branch3/`: **`0`**
- Non-`.py` executables in `gen26_saturation_and_branch3/`: **`0`**
- Leftover files in `/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch/`: **`0`**
- Modified tracked files in `/home/callard/shannon/` (`git status --short --untracked-files=no`): **`0`**

---

## 4. Honest Prose-vs-JSON Cross-Check & Serialization Notes

Every headline metric and table value in `REPORT_GEN26_TRACK1.md` and `REPORT_GEN26_TRACK2.md` matches its corresponding JSON artifact, with the following **minor non-mathematical discrepancies / notes** flagged honestly:

1. **Dual-Weight Serialization Gap (`probeG26_1B_out.json`):** While `(2, 3)` embeds its complete `3,133`-coset primal witness (`primal_witness_b85`), `probeG26_1B_out.json` does **not** serialize the dual edge-weight vectors $\lambda_e$ for `(2, 6)`, `(3, 6)`, or the `(13, 4)`/`(14, 4)` contraction orbits (only their scalar summary metrics). Our independent verifier resolved this by synthesizing and certifying its own dual witnesses from scratch across ALL `10.77M` zero cosets for `(2, 6)` and `(3, 6)` and across ALL zero cosets for the `5` spot-checked `(13, 4)`/`(14, 4)` orbits.
2. **`REPORT_GEN26_TRACK1.md` line 52 (minor typo):** States `k = 8 (57, 16): 1.700780% (99.99998% absorbing)`. Exact JSON ratio `empty_set_absorbing_frac / zero_coset_frac` is `0.99999999983` = **`99.99999998%`** (3 missing nines — conservative typo).
3. **`REPORT_GEN26_TRACK2.md` line 123 (minor arithmetic slip):** States `Eliminating depth 7 moved 99.97% of compute to depth-5 (1.62B) and depth-6 (3.10B) update_diffset calls (19.8M calls/sec on 14T CPU)`. Exact JSON node share `(d5 + d6) / (d1..d6)` is `4,726,302,900 / 4,757,326,961` = **`99.35%`** (not `99.97%`; `d4` is `30,847,334` = `0.65%`), and `(d5 + d6) / 240.005s = 19.69M calls/sec` (`19.82M calls/sec` is total `d1..d6` nodes/sec).
4. **`REPORT_GEN26_TRACK2.md` line 15 & line 19 (negligible rounding):** Line 15 states `<= 7.67 x 10^{-13}` at $\xi = 0$, whereas exact JSON `err_at_0 = 7.67386e-13` (rounds to `7.67e-13`). Line 19 says "with zero residual", whereas `AF_13_4_d6` has `min_psi = -2.22e-16` (floating-point machine epsilon, properly shifted via `eta = 2.22e-16` in the certified root `3.305556`).
