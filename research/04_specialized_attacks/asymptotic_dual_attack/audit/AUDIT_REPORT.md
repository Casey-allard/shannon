# Step 4 Independent Zero-Shared-Code Audit & Workspace Hygiene Report

- **Audit Script:** `/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/audit/verify_all_tracks.py`
- **Machine-Readable Results:** `/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/audit/audit_out.json`
- **Execution Mode:** CPU-only (`OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8`, zero GPU, `PYTHONDONTWRITEBYTECODE=1`, `-B`).
- **Zero-Shared-Code Guarantee:** Zero imports from `track1_ub/` or `track2_lb/`. All SDP solves, umbrella spectra, slice-rank feasibility tests, radix-5/7 FFT 3-wave convolutions, exact $C_7^d$ edge counts, chirality overlaps, and 1D+2D marginal Fourier metrics were implemented and recomputed from scratch.
- **Overall Verdict:** **PASS** (with 2 minor cosmetic report-vs-JSON transcription typos noted in `track2_lb/REPORT_TRACK2_LB.md`; zero mathematical or witness errors).

---

## 1. Track 1 Independent Verification (`track1_ub/`)

### 1.1 Exact Lovász $\vartheta$ & `W32.3` Lock (`< 1e-6`)
Independently solved primal Lovász SDP (`CLARABEL`, `tol=1e-11`) from scratch:

| Graph | Independent SDP $\vartheta$ | Exact Analytical $\vartheta$ | $|\Delta|$ | Verdict |
| :--- | ---: | ---: | ---: | :---: |
| `C_5` | `2.236067977500` | `2.236067977500` ($\sqrt{5}$) | `1.84e-13` | **PASS** |
| `C_7` | `3.317667207394` | `3.317667207394` | `3.05e-13` | **PASS** |
| `C_7^c` | `2.109916264175` | `2.109916264175` | `3.42e-13` | **PASS** |
| `C_7 x C_7^c` | `7.000000000416` | `7.000000000000` | `4.16e-10` | **PASS** |

### 1.2 Probe 1A: Minimal Umbrellas, $C_7 \not\subset \mathbb{R}^3$, & Bipartite Purity Spot-Checks
- **Minimal OR Ranks:** Verified exact optimal circulant Gram matrices have rank `3` (`C_5`), `3` (`C_7^c`), and **`5` (`C_7`)** with `max_norm_err = 0.0`, `max_non_edge_ip = 0.0`, `handle_fid_err <= 1.11e-16`.
- **$C_7$ $\mathbb{R}^3$-Impossibility Proof:** Independently verified all 5 non-edge forcing conditions on `{0, 2, 4}` $\to$ `phi_6 // e_1`, `phi_1 // e_2`, `phi_3 // e_3`, leaving `phi_5` orthogonal to all of $\mathbb{R}^3$. **PASS**.
- **Bipartite Reduced Density Matrix Purity (`P_2`, `R_eff`, `S_1`):** Independently recomputed from raw certified witnesses (`seed_d5_367.txt`, `witness_wa_c1_c5_c7_d3_pow8_12143.json` `h in {0,1}`, Baumert `C_7^2 (10)`, `C_5^2 (5)`):

| Witness | Computed $P_2$ | Reported $P_2$ | $|\Delta P_2|$ | Computed $R_{\mathrm{eff}}$ | Computed $S_1$ (bits) | Verdict |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| `C_5^2 (5)` | `1.000000000000` | `1.000000000000` | `4.88e-15` | `1.000000` | `0.000000` | **PASS** |
| `C_7^2 (10)` | `0.859439177870` | `0.859439177870` | `4.44e-16` | `1.163549` | `0.486144` | **PASS** |
| `C_7^3 (33)` | `0.851306794680` | `0.851306794680` | `2.44e-15` | `1.174665` | `0.547153` | **PASS** |
| `C_7^5 (367)` | `0.842035000579` | `0.842035000579` | `2.22e-16` | `1.187599` | `0.750744` | **PASS** |

### 1.3 Probe 1B: Non-Equivariant Cherry-3-Tensor Slice-Rank Spot-Checks
Independently ran multi-start L-BFGS-B feasibility optimization on the full cherry-allowed support $\mathcal{T}_3^{\mathrm{cherry}}(G)$:
- `C_5`: slice rank `2` infeasible (`(2,0,0)` min loss `1.58e-3`, `(1,1,0)` min loss `1.000`); slice rank `3` feasible (`(1,1,1)` min loss `6.97e-16`).
- `C_7`: slice rank `3` infeasible (`(3,0,0)` min loss `2.51e-2`, `(1,1,1)` min loss `1.000`); slice rank `4` feasible (`(4,0,0)` min loss `3.11e-15`).
- `probe1b_out.json` $\alpha^*$ values (`2.5`, `3.5`, `7/3`) exact (`err = 0.0`). **PASS**.

### 1.4 Probe 1C: Exact Radix-5 / Radix-7 FFT 3-Wave Stop-Band Self-Convolution
Independently recomputed via `np.fft.fftn` / `ifftn` from scratch:

| Witness | $R_d/q(0)$ | $\|W_{\mathrm{3wave}}\|_2$ | $\cos(W, C)$ | $E/|I|^3$ | Max $|\Delta|$ vs `probe1c_out.json` | 3-Wave Identity Err | Verdict |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `C_5^2 (5)` | `3.01e-33` | `5.61e-16` | `0.000000` | `1.000000` | `0.0` | `3.11e-16` | **PASS** |
| `C_7 x C_7^c (7)` | `3.82e-33` | `7.99e-16` | `0.000000` | `1.000000` | `0.0` | `2.38e-16` | **PASS** |
| `C_7^3 (33)` | `0.106584` | `21.580447` | `-0.139372` | `0.228428` | `3.55e-15` | `3.14e-15` | **PASS** |
| `C_7^5 (367)` | `0.095212` | `523.830928` | `+0.762266` | `0.135022` | `1.14e-13` | `7.11e-14` | **PASS** |

---

## 2. Track 2 Independent Verification (`track2_lb/`)

### 2.1 100% Exact Independent Verification of ALL Saved `.txt` Coordinate Witnesses
All 4 `.txt` witnesses in `track2_lb/` were audited with **100% exact independence checks (zero sampling)** — direct all-pairs for $d = 7, 8$, and exact 4-coordinate spatial-hash bucket verification over all $3^4 = 81$ neighbor offsets for $d = 9$ (`26,754` vertices) and $d = 10$ (`74,088` vertices) — promoting `d=9` and `d=10` from `bf_edges: null` to **100% exact zero-edge verified**:

| Witness File | $d$ | $N_d$ | $N_d^{1/d}$ | Dups | Exact $C_7^d$ Edges | $|S \cap (-S)|$ | `effMult` | `maxF/M` | `leak012` | Max $|\Delta|$ vs `probe2b_out.json` | Verdict |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `witness_chiral_d7.txt` | 7 | 3,430 | `3.199205` | 0 | **0** | **0** | `1.000000` | `0.000000` | `0.289839` | `3.88e-7` | **PASS** |
| `witness_chiral_d8.txt` | 8 | 10,290 | `3.173598` | 0 | **0** | **0** | `2.732381` | `0.748597` | `0.426419` | `2.34e-7` | **PASS** |
| `witness_chiral_d9.txt` | 9 | 26,754 | `3.104074` | 0 | **0** | **0** | `1.921105` | `0.521499` | `0.820148` | `4.64e-7` | **PASS** |
| `witness_chiral_d10.txt` | 10 | 74,088 | `3.068844` | 0 | **0** | **0** | `1.000000` | `0.000000` | `1.180622` | `2.97e-7` | **PASS** |

*(All differences `< 5e-7` are solely due to 6-decimal rounding in `probe2b_out.json`.)*

### 2.2 Probe 2A `d=6, M=950 -> disc=487 (vol=0.5126 > 0.50)` Verification
Independently reconstructed Baumert floor points $x(t) = \lfloor 7 (t \cdot a \bmod 950) / 950 \rfloor$ for $a = [1, 3, 9, 27, 81, 243]$:
- Continuous star size: `6` (exact match with `probe2a_out.json`), continuous edges `2,850`.
- Discrete Baumert conflict edges: `199`, survival fraction `199 / 2850 = 0.069825` (exact match to 6 decimals).
- Discrete conflict graph has max degree `1` (`552` isolated vertices + `199` disjoint edges), confirming `vol > 0.50` (`487/950 = 0.5126` via harmonic superlevel window; exact discrete MIS is `751/950`) with `0` conflicts. **PASS**.

### 2.3 Minor Report-vs-JSON Discrepancies Flagged (Cosmetic Only)
1. **`track2_lb/REPORT_TRACK2_LB.md` Table 1A (`Stage 23 Mod-7 Root` column):** Lists `3.166674 / 3.165574 / 3.164915 / 3.164475 / 3.164161` for $d = 6, 8, 10, 12, 14$, whereas `probe2a_out.json` has the exact values `(105 * 10^{k-2})^{1/(2k)} = 3.188097 / 3.181623 / 3.177744 / 3.175161 / 3.173317`. (The coupled Beatty block tower still beats the exact Stage 23 baseline at every dimension.)
2. **`track2_lb/REPORT_TRACK2_LB.md` Table 1B (`d=10` row):** Lists `m = 3` and `Continuous N = 1,920`, whereas `probe2a_out.json` has `m_torus = 2` and `cont_N = 1919`.

---

## 3. Strict Workspace & Read-Only Hygiene Audit

| Check | Result | Verdict |
| :--- | :--- | :---: |
| Stray executables (non-`.py`), `.pyc`, `.bin`, `.o`, `.so` in `asymptotic_dual_attack/` | Empty (`0` files) | **PASS** |
| `__pycache__` directories in `asymptotic_dual_attack/` | Empty (`0` dirs) | **PASS** |
| Scratch dir (`.../61f39c30-.../scratch`) | Empty (`0` files) | **PASS** |
| `git status --short --untracked-files=no` on all read-only paths | Empty (`0` modified tracked files) | **PASS** |

*(Note: `git status --short` without `--untracked-files=no` shows 8 pre-existing untracked files/dirs — `HANDOFF_NEXT_WINDOW.md`, `RESEARCH_CHARTER.md`, `research/03_charter_probes/charter_p1..p4/`, `research/02_discovery_stages/stage23/cycle2/`, `research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean` — all with modification timestamps from `07:51–12:27`, predating the `17:18` creation of `asymptotic_dual_attack/`.)*
